#include "founder.hpp"
#include "io.hpp"
#include "utility.hpp"
#include "microsim.hpp"
#include "thermo.hpp"

// the headers from shared/htp_cuda/functions
#include "matrix_old.hpp"

// include local gsl headers
#include <gsl/gsl_errno.h>
#include <gsl/gsl_spline.h>

void MicroSim_TDB_Handler::init_file_names(std::vector<std::string>& phase_names)
{
    std::string file_path ;
    std::size_t i ;
    for(i = 0 ; i < phase_names.size() -1 ; i++){
        file_path = dir_path + "/" + comp_file_ID + phase_names[i] + filextension ;
        comp_files.push_back(file_path);
    }
    for(i = 0 ; i < phase_names.size() ; i++){
        file_path = dir_path + "/" + hesn_file_ID + phase_names[i] + filextension ;
        hess_files.push_back(file_path);
    }
}

bool MicroSim_TDB_Handler::check_if_files_exist( std::ostream& os)
{
    int exists = 0 ;
    exists += io::path_exists(dir_path.c_str(), os) ? 0 : 100 ;
    for(auto f : comp_files){
        exists += io::path_exists(f.c_str(), os) ? 0 : 100;
    }
    for(auto f : hess_files){
        exists += io::path_exists(f.c_str(), os) ? 0 : 100;
    }
    return exists == 0 ;
}

MicroSim_TDB_Handler::MicroSim_TDB_Handler() {}

MicroSim_TDB_Handler::MicroSim_TDB_Handler(MicroSim::ThermoParameters &thermoPara, std::ostream &os)
{
    os << "\n### MicroSim_TDB_Handler";
    dir_path = MicroSim::tdbdir ;
    // generate all the infile names
    init_file_names(thermoPara.tdb_phases.data);
    // check if all files exist
    if(!check_if_files_exist(os)){
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }
    os << "\n### MicroSim_TDB_Handler done!";
    os.flush() ;
}


/// @brief This is copied from the CUDA based solver code
void MicroSim_TDB_Handler::calculate_free_energy_coefficients_F4_old(MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os)
{
    os << "\n### calculate_free_energy_coefficients_F4_old";

    std::vector<std::string> allfiles ;
    allfiles.insert( allfiles.end(), comp_files.begin(), comp_files.end() );
    allfiles.insert( allfiles.end(), hess_files.begin(), hess_files.end() );
    unsigned long num_lines = 0 ;
    for(auto file : allfiles){
        num_lines = io::get_num_lines(file) -1 ; // -1 for header
        os << "\n- file `" << file << "` has $" << num_lines << "$ lines;";
    }
    allfiles.clear();
    os << "\n- **WARNING** The files must have the same number of lines and the same temperature column (this check will be implemented later!)";
    os.flush() ;

    // allocate arrays 
    unsigned long np = thermoPara.num_phase.data ;
    unsigned long nc = thermoPara.num_comp.data ;

    double ****comp_ES  = utility::mallocate_4D(np, nc-1,    2, num_lines);
    double ****ThF      = utility::mallocate_4D(np, nc-1, nc-1, num_lines);
    double   **T_ES     = utility::mallocate_2D(np, num_lines);
    double   **T_ThF    = utility::mallocate_2D(np, num_lines);

    // read the files
    FILE *fp;
    unsigned int line_id = 0, p, ci, cj, err;
    std::string line, val;
    for (p = 0; p < np-1; p++){

        fp = fopen( comp_files[p].c_str(), "r") ;
        os << "\n- reading " << comp_files[p]  ;
        err = fscanf(fp, "%*[^\n]\n");
        
        //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
        
        for (line_id = 0; line_id < num_lines-1; line_id++){
            err = fscanf(fp, "%lf,", &T_ES[p][line_id]);
            for (ci = 0; ci < nc-1; ci++){
                err = fscanf(fp, "%lf,", &comp_ES[p][ci][0][line_id]);
                //os << "\ncomp_ES[" << p << "][" << ci << "][0][" << line_id <<"] = " << comp_ES[p][ci][0][line_id] ;
                //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
            }
            for (ci=0; ci < nc-1; ci++){
                err = fscanf(fp, "%lf,", &comp_ES[p][ci][1][line_id]);
                //os << "\ncomp_ES[" << p << "][" << ci << "][1][" << line_id <<"] = " << comp_ES[p][ci][1][line_id] ;
                //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
            }
        }
        os << " done!";
        fclose(fp);
    }
    for (p = 0; p < np; p++){
        fp = fopen(hess_files[p].c_str(), "r");
        os << "\n- reading " << hess_files[p]  ;
        err = fscanf(fp, "%*[^\n]\n");
        //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
        for (line_id = 0; line_id < num_lines-1; line_id++){
            err = fscanf(fp, "%lf,", &T_ThF[p][line_id]);
            //os << "\nT_ThF[" << p << "][" << line_id << "] = " << T_ThF[p][line_id] ;
            //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
            for (ci = 0; ci < nc-1; ci++){
                err = fscanf(fp, "%lf,", &ThF[p][ci][ci][line_id]);
                //os << "\nThF[" << p << "][" << ci << "][" << ci<< "][" << line_id << "] = " << ThF[p][ci][ci][line_id] ;
                //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
            }
            for (cj = 0; cj < nc-1; cj++){
                for (ci = cj+1; ci < nc-1; ci++){
                    err = fscanf(fp, "%lf,",&ThF[p][cj][ci][line_id]);
                    ThF[p][ci][cj][line_id] = ThF[p][cj][ci][line_id];
                    //os << "\nThF[" << p << "][" << cj << "][" << ci<< "][" << line_id << "] = " << ThF[p][cj][ci][line_id] ;
                    //if(!err){std::cerr << "\n\n ERROR !!!\n- error in reading line "<< line_id << " in file " << comp_files[p] << "\n\n";}
                }
            }
        }
        os << " done!" ;
        fclose(fp);
    }
    os << "\n- file reading done!";
    os.flush() ;
    gsl_interp_accel ****acc_ES     = (gsl_interp_accel****)malloc((np-1)*sizeof(gsl_interp_accel***));
    gsl_spline       ****spline_ES  = (gsl_spline ****)malloc((np-1)*sizeof(gsl_spline***));
    gsl_interp_accel ****acc_ThF    = (gsl_interp_accel****)malloc(np*sizeof(gsl_interp_accel***));
    gsl_spline       ****spline_ThF = (gsl_spline****)malloc(np*sizeof(gsl_spline***));
    os << "\n- gsl_interp initialized!";
    os.flush() ;

    for (p = 0; p < np; p++){
        acc_ThF[p]    = (gsl_interp_accel***)malloc((nc-1)*sizeof(gsl_interp_accel**));
        spline_ThF[p] = (gsl_spline***)malloc((nc-1)*sizeof(gsl_spline**));
        for (ci = 0; ci < nc-1; ci++){
            acc_ThF[p][ci]    = (gsl_interp_accel**)malloc((nc-1)*sizeof(gsl_interp_accel*));
            spline_ThF[p][ci] = (gsl_spline**)malloc((nc-1)*sizeof(gsl_spline*));
            for (cj = 0; cj < nc-1; cj++){
                acc_ThF[p][ci][cj]    = gsl_interp_accel_alloc();
                spline_ThF[p][ci][cj] = gsl_spline_alloc (gsl_interp_cspline, num_lines-1);
                gsl_spline_init (spline_ThF[p][ci][cj], T_ThF[p], ThF[p][ci][cj], num_lines-1);
            }
        }
    }
    for (p = 0; p < np-1; p++){
        acc_ES[p]     = (gsl_interp_accel***)malloc((nc-1)*sizeof(gsl_interp_accel**));
        spline_ES[p]  = (gsl_spline***)malloc((nc-1)*sizeof(gsl_spline**));
        for (ci = 0; ci < nc-1; ci++){
            acc_ES[p][ci]     = (gsl_interp_accel**)malloc((nc-1)*sizeof(gsl_interp_accel*));
            spline_ES[p][ci]  = (gsl_spline**)malloc((nc-1)*sizeof(gsl_spline*));
            for (cj = 0; cj < 2; cj++){
                acc_ES[p][ci][cj]    = gsl_interp_accel_alloc();
                spline_ES[p][ci][cj] = gsl_spline_alloc (gsl_interp_cspline, num_lines-1);
                gsl_spline_init(spline_ES[p][ci][cj],  T_ES[p], comp_ES[p][ci][cj], num_lines-1);
            }
        }
    }
    os << "\n- gsl_spline_init initialized!";
    os.flush() ;
    utility::deallocate_4D(comp_ES, np, nc-1, 2);
    utility::deallocate_4D(ThF, np, nc -1, nc -1);
    utility::deallocate_2D(T_ES, np);
    utility::deallocate_2D(T_ThF, np);
    
    double T = simPara.temperature.data ;
    // function_F_04_function_A
    for (p = 0; p < np; p++) {
        for(cj = 0; cj <nc-1; cj++) {
            for(ci = 0; ci <nc-1; ci++) {
                if (cj == ci) {   
                    simPara.F0_A.data[p*(nc-1)*(nc-1)+cj*(nc-1)+ci] = 0.5*gsl_spline_eval(spline_ThF[p][cj][ci], T, acc_ThF[p][cj][ci]) ;
                }
                else{
                    simPara.F0_A.data[p*(nc-1)*(nc-1)+cj*(nc-1)+ci] = gsl_spline_eval(spline_ThF[p][cj][ci], T, acc_ThF[p][cj][ci]);
                }
            }
        }
    }


    // function_F_04_function_B
    double* c_liq = new double[nc-1];
    double* c_sol = new double[nc-1];

    double sum_c = 0.0;

    for (p = 0; p < np; p++){
        if (p == np-1){
            for (cj = 0; cj < nc-1; cj++){
                simPara.F0_B.data[(np-1)*(nc-1)+cj] = 0.0 ;
            }
            simPara.F0_C.data[np-1] = 0 ;
        }
        else{
            for (cj = 0; cj < nc-1; cj++){
                for (ci = 0; ci < nc-1; ci++){
                    c_liq[ci] = gsl_spline_eval(spline_ES[p][ci][1], T, acc_ES[p][ci][1]);
                    c_sol[ci] = gsl_spline_eval(spline_ES[p][ci][0], T, acc_ES[p][ci][0]);
                    if (ci != cj){
                        sum_c += simPara.F0_A.data[(np-1)*(nc-1)*(nc-1) +ci*(nc-1)+cj]*c_liq[ci] - simPara.F0_A.data[p*(nc-1)*(nc-1) +ci*(nc-1)+cj]*c_sol[ci];
                    }
                        
                }// end of ci loop
                simPara.F0_B.data[p*(nc-1)+cj] = 2.0*(simPara.F0_A.data[(np-1)*(nc-1)*(nc-1)+cj*(nc-1)+cj]*c_liq[cj] - simPara.F0_A.data[p*(nc-1)*(nc-1)+cj*(nc-1)+cj]*c_sol[cj]) + sum_c;
            }

            sum_c = 0.0;

            for (ci = 0; ci < nc-1; ci++){
                c_liq[ci] = gsl_spline_eval(spline_ES[p][ci][1], T, acc_ES[p][ci][1]);
                c_sol[ci] = gsl_spline_eval(spline_ES[p][ci][0], T, acc_ES[p][ci][0]);
            }

            for (cj = 0; cj < nc-1; cj++){
                for (ci = 0; ci < nc-1; ci++){
                    if (cj <= ci)
                        sum_c += simPara.F0_A.data[p*(nc-1)*(nc-1)+cj*(nc-1)+cj]*c_sol[cj]*c_sol[ci] - simPara.F0_A.data[(np-1)*(nc-1)*(nc-1)+cj*(nc-1)+cj]*c_liq[cj]*c_liq[ci];
                }
            }
            simPara.F0_C.data[p] = sum_c;
            sum_c = 0.0;
        }
    }
    delete [] c_liq ;
    delete [] c_sol ;

    os << "\n- calculated:";
    simPara.temperature.print(os) ;
    simPara.F0_A.print(os) ;
    simPara.F0_B.print(os) ;
    // simPara.F0_Beq.print(os) ;
    simPara.F0_C.print(os) ;

    os << "\n### calculate_free_energy_coefficients_F4_old done!";
    os.flush() ;
}

static void print3Dmatrix(double *** mat, size_t s1, size_t s2, size_t s3, std::string name, std::ostream& os)
{
    unsigned int i,j,k;
    for(k=0; k<s1   ; k++){
    for(i=0; i<s2 ; i++){
    for(j=0; j<s3 ; j++){
        os << "\n- "<<name<<"["<<k<<"]["<<i<<"]["<<j<<"] = " << mat[k][i][j] << ";";
    }}}
    os.flush() ;
}

void MicroSim_TDB_Handler::calculate_tau_old(MicroSim::ThermoParameters &thermoPara, MicroSim::SimulationParameters<double> &simPara, std::ostream &os)
{    
    os << "\n### calculate_tau" ;
    //double Tol      = 1e-9  ;
    double sum      = 0.0   ;
    double minTau   = -1e12 ;

    unsigned int np = simPara.num_phase.data ;
    unsigned int nc = simPara.num_comp.data  ;

    double ***dmudc =  MicroSim_old::Malloc3M(np, nc-1, nc-1);

    unsigned int i, j, k, index;
    for (i = 0; i < np; i++){
        for (j = 0; j < nc-1; j++){
            for (k = 0; k < nc-1; k++){
                index = k + j*(nc-1) + i*(nc-1)*(nc-1) ;
                if (j == k){
                    dmudc[i][j][k] = 2.0*simPara.F0_A.data[index];
                }
                else{
                    dmudc[i][j][k] = simPara.F0_A.data[index];
                }
            }
        }
    }
    print3Dmatrix(dmudc, np, nc-1, nc-1, "dmudc", os) ;

    // Mobility matrix
    double *** diff = MicroSim_old::Malloc3M(np,nc-1,nc-1) ;
    double *** mobi = MicroSim_old::Malloc3M(np,nc-1,nc-1) ;
    for(k=0; k<np   ; k++){
    for(i=0; i<nc-1 ; i++){
    for(j=0; j<nc-1 ; j++){
        index = k*(nc-1)*(nc-1) + i*(nc-1) + j ;
        diff[k][i][j] = simPara.diffusivity.data[index] ;
        mobi[k][i][j] = simPara.mobility.data   [index] ;
    }}}

    for (i = 0; i < np; i++){
    double **inverted = MicroSim_old::MallocM(nc-1, nc-1);
    double **dmudc_local = MicroSim_old::MallocM(nc-1, nc-1);
        for (j = 0; j < nc-1; j++){ for (k = 0; k < nc-1; k++){
                dmudc_local[j][k] = dmudc[i][j][k];
        }}
        MicroSim_old::matinvnew(dmudc_local, inverted, nc-1);
        MicroSim_old::matrixMultiply(diff[i], inverted, mobi[i], nc-1);
    MicroSim_old::FreeM(inverted, nc-1);
    MicroSim_old::FreeM(dmudc_local, nc-1);
    }
    
    print3Dmatrix(diff, np, nc-1, nc-1, "diff", os) ;
    print3Dmatrix(mobi, np, nc-1, nc-1, "mobi", os) ;

    MicroSim_old::Free3M(diff, np, nc-1);
    
    // Relaxation Coefficients
    double **mobilityInv = MicroSim_old::MallocM(nc-1, nc-1);
    double deltac[nc-1], deltamu[nc-1];
    double **inverted = MicroSim_old::MallocM(nc-1, nc-1);

    // Reusing inverted to hold mobility of the reference phase
    for (i = 0; i < nc-1; i++){
        for (j = 0; j < nc-1; j++){
            inverted[i][j] = mobi[np-1][i][j] ;
        }
    }
    
    for(i=0;i<np;i++){
        for(j=0;j<nc-1;j++){
            for(k=0;k<nc-1;k++){
                simPara.mobility.data[i*(nc-1)*(nc-1) + j*(nc-1)+k] = mobi[i][j][k] ;
            }
        }
    }
    
    MicroSim_old::Free3M(mobi, np, nc-1);
    MicroSim_old::matinvnew(inverted, mobilityInv, nc-1);
    print3Dmatrix(&mobilityInv, 1, nc-1, nc-1, "mobiInv", os) ;

    double kappa = 0 ;
    double th_ij = 0 ;
    unsigned int a ;
    for (a = 0; a < np-1; a++)
    {
        for (k = 0; k < nc-1; k++){
            deltac[k] = simPara.ceq.data[a*np*(nc-1)+(np-1)*(nc-1)+k]-simPara.ceq.data[a*np*(nc-1)+a*(nc-1)+k];
        }
        for (i = 0; i < nc-1; i++){
            deltamu[i] = 0.0;
            for (j = 0; j < nc-1; j++){
                deltamu[i] += deltac[j]*mobilityInv[i][j];
            }
        }
        sum = 0.0;
        for (i = 0; i < nc-1; i++){
            sum += deltac[i]*deltamu[i];
        }
        kappa = simPara.kappaPhi.data[ a*np + np-1 ] ;
        th_ij = simPara.theta_ij.data[ a*np + np-1 ] ;

        simPara.tau.data[a*np + np-1] = (3.0*0.783333*kappa*sum)/(th_ij*simPara.molar_volume.data);
        simPara.tau.data[(np-1)*np + a] = simPara.tau.data[a*np + np-1];

        if (a == 0){
            minTau = simPara.tau.data[a*np + np-1];
        }
        if (simPara.tau.data[a*np + np-1] > minTau){
            minTau = simPara.tau.data[a*np + np-1];
        }

    }
    unsigned int b ;
    for (a = 0; a < np; a++) {
    for (b = 0; b < np; b++) {
            simPara.tau.data[a*np+ b] = 1.0/minTau ;
            simPara.relax_coeff.data[a*np + b] = 1.0/minTau ;
    }}

    simPara.tau.print(os) ;
    simPara.relax_coeff.print(os) ;

    MicroSim_old::FreeM(mobilityInv, nc-1);
    MicroSim_old::FreeM(inverted, nc-1);
    MicroSim_old::Free3M(dmudc, np, nc-1);

    os << "\n### calculate_tau done!" ;

}

void MicroSim_TDB_Handler::operator()(MicroSim::ThermoParameters &thermoPara, MicroSim::SimulationParameters<double> &simPara, std::ostream &os)
{
    os << "\n### MicroSim_TDB_Handler()" ;
    // calculate all the free energy parameters
    calculate_free_energy_coefficients_F4_old(thermoPara, simPara, os) ;
    
    // initialize and calculate the following
    unsigned int np = simPara.num_phase.data, i, j, k ;
    for(i = 0 ; i < np ; i ++)
    {
        simPara.theta_i.data[i] = 0.0 ;
        for(j = 0 ; j < np ; j ++){
            if( i != j ){
                simPara.kappaPhi.data[i*np+j] = (3.0*simPara.gamma.data[i*np+j]*simPara.epsilon.data) / (2.0*simPara.alpha.data) ;
                simPara.theta_ij.data[i*np+j] =  6.0*simPara.alpha.data  * simPara.gamma.data[i*np+j] / simPara.epsilon.data ;
            }else{
                simPara.kappaPhi.data[i*np+j] = 0.0 ;
                simPara.theta_ij.data[i*np+j] = 0.0 ;
            }

            for(k = 0 ; k < np ; k ++){
                simPara.theta_ijk.data[i*np*np +j*np + k] *= 6.0*simPara.alpha.data/simPara.epsilon.data ; ;
            }

        }
    }
    
    simPara.theta_i.print(os) ;
    simPara.theta_ij.print(os) ;
    simPara.theta_ijk.print(os) ;
    simPara.kappaPhi.print(os) ;

    // calculate Tau
    calculate_tau_old(thermoPara, simPara, os) ;

    os << "\n### MicroSim_TDB_Handler() done!" ;
}

void MicroSim_TDB_Handler::calculate_free_energy_coefficients_F4(MicroSim::ThermoParameters& thermoPara, MicroSim::SimulationParameters<double>& simPara, std::ostream& os)
{
    // to write the thermo files into p tmp folder to keep watch on what is being read
    // std::ofstream thermo_ofs{"./tmp/thermo_data.csv"};

    // read all the composition data
    auto compDataMaps = new std::map<std::string, std::vector<double>>[comp_files.size()];
    for(unsigned int i = 0 ; i < comp_files.size() ; i++ ){
        io::read_csv_as_map(compDataMaps[i], comp_files.at(i), os);
        // io::print_col_map(compDataMaps[i], thermo_ofs);
    }
    // read the hessian files
    auto hessDataMaps = new std::map<std::string, std::vector<double>>[hess_files.size()];
    for(unsigned int i = 0 ; i < hess_files.size() ; i++ ){
        io::read_csv_as_map(hessDataMaps[i], hess_files.at(i), os);
        // io::print_col_map(hessDataMaps[i], thermo_ofs);
    }
    os << "\n- file reading done!";
}


void MicroSim_TDB_Handler::print_info(std::ostream &os)
{
    os << "\n### MicroSim_TDB_Handler::info";
    //os << "\n```sh" ;
    os << "\nTDB_DIR_PATH= " << dir_path ;
    os << "\nCOMP_FILES= " ;
    for(auto f : comp_files){
        os << f << " " ;
    }
    os << "\nHESS_FILES= " ;
    for(auto f : hess_files){
        os  << f << " " ;
    }
    os << "\n### MicroSim_TDB_Handler::info done!";
}

