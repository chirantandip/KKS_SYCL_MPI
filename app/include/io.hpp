#pragma once

#include<sys/stat.h>
#include<string>
#include<regex>
#include<iostream>
#include<fstream>
#include<map>
#include <cctype> // for std::tolower
#include <locale> // for std::locale

namespace io{
    
    bool is_directory(const char *path) ;
    bool is_regularfile(const char *path) ;
    bool is_regularfile(const char *path, struct stat &info) ;
    void create_directory(const char *path, std::ostream &os = std::cerr);
    bool path_exists(const char * path, std::ostream &os = std::cerr);
    bool is_a_vtk_file(const std::string& path, std::ostream &os) ;
    // for lowercse string conversion
    std::string to_lowercase(const std::string& str) ;

    unsigned long get_num_lines(std::string fpath);

    template<typename data_type>
    void print_array(data_type *arr, unsigned long size,  std::ostream &os = std::cerr) ;

    void read_file_as_string(std::string & content, const std::string fpath, std::ostream &os = std::cerr) ;
    void read_file_as_multimap(std::multimap<std::string, std::vector<std::string>>& contentmap, const std::string fpath, std::ostream &os = std::cerr) ;
    void read_file_as_map(std::map<std::string, std::vector<std::string>>& contentmap, const std::string fpath, std::ostream &os = std::cerr) ;

    void read_csv_as_map(std::map<std::string, std::vector<double>>& dataMap, std::string fpath, std::ostream &os = std::cerr);

    void fill_map_from_map_with_names(std::map<std::string, long>& fillMap, std::map<std::string, std::vector<std::string>>& fromMap, std::vector<std::string>& names, std::ostream& os = std::cerr);

    void write_field_2D_as_csv(double *& Field, long sy, long sx, std::string fpath, std::ostream &os = std::cerr);

    template<typename data_type>
    void write_field2D_as_csv(data_type **Field, unsigned long sy, unsigned long sx, std::string fpath, data_type ** buffer = nullptr) ;
    template<typename data_type>
    void write_field3D_as_csv(data_type *** Field, unsigned long sz, unsigned long sy, unsigned long sx, std::string fpath, data_type *** buffer = nullptr);

    template<typename data_type>
    void writeVTK_ASCII_3D(std::string filename,  data_type **field, long np, long sz, long sy, long sx) ;

    void print_inp_multimap(const std::multimap<std::string, std::vector<std::string>>& inMap, std::ostream& os = std::cerr) ;
    void print_inp_multimap(const std::multimap<std::string, long>& inMap, std::ostream& os = std::cerr) ;
    void print_col_map(const std::map<std::string, std::vector<double>>& colMap, std::ostream& os = std::cerr) ;
    void print_vector(const std::vector<std::string>& datavec, std::ostream& os = std::cerr);

}