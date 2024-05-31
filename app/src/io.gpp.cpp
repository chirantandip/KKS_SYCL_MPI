#include "founder.hpp"
#include "io.hpp"

bool io::is_directory(const char *path)
{ 
    struct stat info;
    return (stat(path, &info) == 0) && (S_ISDIR(info.st_mode)) ;
}

bool io::is_regularfile(const char *path)
{
    struct stat info;
    return (stat(path, &info) == 0) && (S_ISREG(info.st_mode)) ;
}

bool io::is_regularfile(const char *path, struct stat& info)
{
    return (stat(path, &info) == 0) && (S_ISREG(info.st_mode)) ;
}

bool io::path_exists(const char * path, std::ostream &os)
{
    os << "\n- path `" << path << "`";
    struct stat info;
    if(stat(path, &info) == 0){
        os<< " exists and is ";
        if(S_ISREG(info.st_mode)){
            os<< "a regular file";
        }else if(S_ISDIR(info.st_mode)){
            os<< "a directory" ;
        }else{
            os<< "neither a file or a directory";
        }
        return true ;
    }else{
        os<< " does not exist!" ;
        return false ;
    }
}

void io::create_directory(const char * path, std::ostream &os)
{
    os<< "- directory: `" << path << "`" ;
    if(io::is_directory(path)){
        os<< " exists!" ;
    }else{
    if(mkdir(path, 0777) == 0){ 
        os<< " is created!" ;
    }else{ 
        os<< "\n is not created\n" ;
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }
    }
}

bool io::is_a_vtk_file(const std::string& path, std::ostream &os) {
    
    os << "\n#### io::is_a_vtk_file" ;

    if(!io::path_exists(path.c_str(), os)){
        ExitWithStyle(os) ;
    }

    size_t dot_in_filename = path.find_last_of('.');
    if (dot_in_filename == std::string::npos || path.substr(dot_in_filename) != ".vtk"){
        os << "\n- does not have extension .vtk";
        return false;
    }

    os << "\n- has extension .vtk";

    // Attempt to open the file
    std::ifstream file(path);
    if (!file.is_open()) {
        return false; 
    }

    os << "\n- could be opened";

    std::string line;
    getline(file, line);
    file.close();

    bool truth = line.find("# vtk DataFile") != std::string::npos ;

    if(truth){
        os << "\n- has `# vtk DataFile` in first line";
    }else{
        os << "\n- does not have `# vtk DataFile` in first line";
    }

    os.flush() ;
    return truth;
}

std::string io::to_lowercase(const std::string &str)
{
    std::string result;
    result.reserve(str.length()); 
    for (char ch : str) {
        if (std::isalpha(ch)) {
            result += std::tolower(ch);
        } else {
            result += ch;
        }
    }
    return result;
}

unsigned long io::get_num_lines(std::string fpath)
{
    unsigned long num_lines = 0;
    std::ifstream file(fpath);
    std::string line;
    while (getline(file, line)) {
        num_lines++;
    }
    file.close();
    return num_lines;
}

template<typename data_type>
void io::print_array(data_type *arr, unsigned long size,  std::ostream &os)
{
    os << "{" ;
    for(unsigned long i = 0 ; i < size; i++){
        os << arr[i] ;
        os.flush();
        if(i!=size-1){
            os << ", " ;
        }
    }
    os << "};";
    os.flush();
    return;
}


void io::read_file_as_string(std::string& content, const std::string fpath, std::ostream &os)
{
    os << "\n- file `" << fpath << "`" ;
    std::ifstream file_stream(fpath) ;
    
    if(!file_stream.is_open()){
        os << " cannot be opened!\n";
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }

    content.assign( (std::istreambuf_iterator<char>(file_stream)), std::istreambuf_iterator<char>() );
    os<< " was read!\n" ;
    file_stream.close();
}

void io::read_file_as_multimap(std::multimap<std::string, std::vector<std::string>>& contentmap, const std::string fpath, std::ostream &os)
{
    os << "\n### io::read_file_as_multimap\n- file `" << fpath << "`" ;

    std::ifstream file_stream(fpath);
    if (!file_stream.is_open()) {
        os << " cannot be opened!\n";
        Error_Handler("file not found", fpath) ;
        exit(EXIT_FAILURE);
    }

    os << " is read " ;
    os.flush() ;

    std::string line, lhs, rhs, val ;
    std::vector<std::string> value_vector ;
    std::smatch line_matched, rhs_array_matched;

    std::regex infile_map_syntax{R"(^\s*([a-zA-Z_]\w*)\s*=\s*(.*)\s*;\s*$)"};
    std::regex infile_arr_syntax{R"(\{([^{}]+)\})"};

    unsigned long gap ;

    while ( std::getline(file_stream, line) )
    {
        gap = 25 ;
        if (std::regex_search(line, line_matched, infile_map_syntax))
        {
            lhs = io::to_lowercase(line_matched[1].str());
            rhs = line_matched[2].str();
            gap -= lhs.size() ;
            os << "\n- matched lhs=[" << lhs  << "]"<< std::setw(gap)<< "rhs=[ " ;
            // if rhs is an array of syntax {x,x,x,x}
            if(std::regex_search(rhs, rhs_array_matched, infile_arr_syntax))
            {   
                std::istringstream matched_array_stream(rhs_array_matched[1].str()) ;
                while ( std::getline(matched_array_stream, val, ',') )
                {
                    val = std::regex_replace(val, std::regex("^\\s+|\\s+$"), "");
                    os << val << " ";
                    value_vector.push_back(val);
                }
            } // else read rhs as value 
            else
            {
                val = std::regex_replace(rhs, std::regex("^\\s+|\\s+$"), "");
                os << val << " ";
                value_vector.push_back(val);
            }
            os<< "]" ;
            contentmap.insert(std::make_pair(lhs, value_vector));
            value_vector.clear();
        }
        os.flush() ;
    }
    os<< "\n### io::read_file_as_multimap done!";
    file_stream.close() ;
}

void io::read_file_as_map(std::map<std::string, std::vector<std::string>>& contentmap, const std::string fpath, std::ostream &os)
{
    os << "\n### io::read_file_as_map\n- file `" << fpath << "`" ;

    std::ifstream file_stream(fpath);
    if (!file_stream.is_open()) {
        os << " cannot be opened!\n";
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }

    os << " is read " ;

    std::string line, lhs, rhs, val ;
    std::vector<std::string> value_vector ;
    std::smatch line_matched, rhs_array_matched;

    std::regex infile_map_syntax{R"(^\s*([a-zA-Z_]\w*)\s*=\s*(.*)\s*;\s*$)"};
    std::regex infile_arr_syntax{R"(\{([^{}]+)\})"};

    unsigned long gap ;

    while ( std::getline(file_stream, line) )
    {
        gap = 25 ;
        if (std::regex_search(line, line_matched, infile_map_syntax))
        {
            lhs = io::to_lowercase(line_matched[1].str());
            rhs = line_matched[2].str();
            gap -= lhs.size() ;
            os << "\n- matched lhs=[" << lhs  << "]"<< std::setw(gap)<< "rhs=[ " ;
            // if rhs is an array of syntax {x,x,x,x}
            if(std::regex_search(rhs, rhs_array_matched, infile_arr_syntax))
            {   
                std::istringstream matched_array_stream(rhs_array_matched[1].str()) ;
                while ( std::getline(matched_array_stream, val, ',') )
                {
                    val = std::regex_replace(val, std::regex("^\\s+|\\s+$"), "");
                    os << val << " ";
                    value_vector.push_back(val);
                }
            } // else read rhs as value 
            else
            {
                val = std::regex_replace(rhs, std::regex("^\\s+|\\s+$"), "");
                os << val << " ";
                value_vector.push_back(val);
            }
            os<< "]" ;
            contentmap.insert(std::make_pair(lhs, value_vector));
            value_vector.clear();
        }
    }
    os<< "\n### io::read_file_as_map done!";
    file_stream.close() ;
}

static void get_csv_column_names(std::vector<std::string>& colnames, std::ifstream& ifs) ; 

void io::read_csv_as_map(std::map<std::string, std::vector<double>>& dataMap, std::string fpath, std::ostream& os)
{
    os << "\n### io::read_csv_as_map\n- file `" << fpath << "`" ;
    std::ifstream file_stream(fpath);
    if (!file_stream.is_open()) {
        os << " cannot be opened!\n";
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }
    os << " is read " ;
    std::string line, val ;

    std::vector<std::string> column_names ;
    get_csv_column_names(column_names, file_stream);
    os << "\n- column_names: ";
    io::print_vector(column_names, os);
    os << ";";

    std::istringstream iss ;
    unsigned long column_no = 0 ;
    while (std::getline(file_stream, line))
    {   
        iss.str(line) ;
        // os << "\n- reading line =`" << line << "`";
        while(std::getline(iss, val, ',')){
            // os << "\n- value =`" << val << "`";
            dataMap[column_names[column_no]].push_back(std::stod(val)) ;
            column_no++ ;
            if(column_no > column_names.size()){
                os << "\n- **WARNING** column_no > column_names.size()";
                continue;
            }
        }
        iss.clear();
        column_no = 0;
    }
    os<< "\n### io::read_csv_as_map done!";
    file_stream.close() ;
}

void io::fill_map_from_map_with_names(std::map<std::string, long> &fillMap, std::map<std::string, std::vector<std::string>> &fromMap, std::vector<std::string> &names, std::ostream& os)
{
    std::map<std::string, std::vector<std::string>>::iterator it ;
    for(auto name : names){
        os << "\n- `" << name ;
        it = fromMap.find(name) ;
        if(it != fromMap.end() ){
            os << "` *found*!" ;
            fillMap.insert(std::make_pair(name, std::stoull(fromMap[name][0])));
        }else{
            os << " **not found**!" ;
        }
    }
}

void io::write_field_2D_as_csv(double *&Field, long sy, long sx, std::string fpath, std::ostream &os)
{
    std::ofstream wfile(fpath);

    if (!wfile.is_open()) {
        os << " could not be opened!\n";
        Close_OStream_Log(os) ;
        exit(EXIT_FAILURE);
    }
    for(long j = 0 ; j < sy; j++){
        for(long i = 0 ; i < sx -1 ; i++){
            wfile << Field[j*sx + i] << ",";
        }
        wfile << Field[j*sx + sx-1] << "\n";
    }
    wfile.close() ;

}

template<typename data_type>
void io::write_field2D_as_csv(data_type **Field, unsigned long sy, unsigned long sx, std::string fpath, data_type ** buffer)
{
    //std::cout << "\n- calling from io write" ;
    std::ofstream wfile(fpath);
    if (!wfile.is_open()) {
        std::cout << " could not be opened!\n";
        exit(EXIT_FAILURE);
    }
    for(unsigned long j = 0; j < sy; j++){
        for(unsigned long i = 0 ; i < sx -1 ; i++){
            wfile << Field[j][i] << "\n";
        }
        wfile << Field[j][sx-1] << "\n";
    }

    wfile.close() ;
}
template<typename data_type>
void io::write_field3D_as_csv(data_type ***Field, unsigned long sz, unsigned long sy, unsigned long sx, std::string fpath, data_type *** buffer)
{
    //std::cout << "\n- calling from io write" ;
    std::ofstream wfile(fpath);
    if (!wfile.is_open()) {
        std::cout << " could not be opened!\n";
        exit(EXIT_FAILURE);
    }
    for(unsigned long k = 0; k < sz; k++){
        for(unsigned long j = 0; j < sy; j++){
            for(unsigned long i = 0 ; i < sx -1 ; i++){
                wfile << Field[k][j][i] << ",";
            }
            wfile << Field[k][j][sx-1] << "\n";
        }
    }
    wfile.close() ;
}
void io::print_inp_multimap(const std::multimap<std::string, std::vector<std::string>> &inMap, std::ostream &os)
{
    os << "\n### io::print_inp_multimap " ;
    for (const auto& pair : inMap) {
        os << "\n- [" <<  pair.first << "] = {";
        for (const auto& value : pair.second) {
            os << value;
            if (&value != &pair.second.back()) {
                os << ", ";
            }
        }
        os << "};";
    }
    os << "\n### io::print_inp_multimap done!" ;
}


void io::print_inp_multimap(const std::multimap<std::string, long> &inMap, std::ostream &os)
{
    os << "\n### io::print_inp_multimap " ;
    for (const auto& pair : inMap) {
        os << "\n- [" <<  pair.first << "] = {" << pair.second << "};" ;
    }
    os << "\n### io::print_inp_multimap done!" ;
}

void io::print_col_map(const std::map<std::string, std::vector<double>> & colMap, std::ostream &os)
{
    os << "\n### io::print_col_map\n" ;
    for (auto it = colMap.begin(); it != colMap.end(); ++it) {
        os << it->first;
        if (std::next(it) != colMap.end()) {
            os << ",";
        }
    }
    os << std::endl;
    unsigned long num_rows = colMap.begin()->second.size();
    for (unsigned long i = 0; i < num_rows; ++i) {
        for (auto it = colMap.begin(); it != colMap.end(); ++it) {
            os << it->second[i];
            if (std::next(it) != colMap.end()) {
                os << ",";
            }
        }
        os << std::endl;
    }
    os << "\n### io::print_col_map done!" ;
}

void io::print_vector(const std::vector<std::string> &datavec, std::ostream &os)
{
    os << "{";
    for(unsigned long i = 0 ; i < datavec.size() ; i++){
        os << datavec[i] ;
        if(i != datavec.size() -1 ){
            os << ", ";
        }
    }
    os << "}";
}

void get_csv_column_names(std::vector<std::string>& colnames, std::ifstream& ifs){
    std::string header;
    if (std::getline(ifs, header)) {
        std::istringstream ss(header);
        std::string columnName;
        while (std::getline(ss, columnName, ',')) {
            colnames.push_back(columnName);
        }
    } else {
        std::cerr << "\n- **ERROR** No header found!" ;
    }
}

template<typename data_type>
void io::writeVTK_ASCII_3D(std::string filename,  data_type **field, long np, long sx, long sy, long sz)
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
    fprintf(fp, "DIMENSIONS %ld %ld %ld\n", sz, sy, sx);
    fprintf(fp, "ORIGIN 0 0 0\n");
    fprintf(fp, "SPACING 1 1 1\n");
    fprintf(fp, "POINT_DATA %ld\n", sz*sy*sx);

    for (long a = 0; a < np; a++)
    {
        fprintf(fp, "SCALARS arr_%s double 1\n", std::to_string(a).c_str());
        fprintf(fp, "LOOKUP_TABLE default\n");

        for (x = 0; x < sx; x++)
        {
            for (y = 0; y < sy; y++)
            {
                for (z = 0; z < sz; z++)
                {
                    fprintf(fp, "%le\n", field[a][x*sy*sz + y*sz + z]);
                }
            }
        }

        fprintf(fp, "\n");
    }

    fclose(fp);
}
