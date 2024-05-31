#pragma once

// the hpc common functions
// and variables

#include<string>
#include<iostream>
#include<vector>
#include "founder.hpp"

namespace hpc{
    // mpi parameters
    inline int procID   = 0; // mpi rank
    inline int numProcs = 1; // mpi size
    // flags
    inline bool use_gpu  = true ; // = true ;
    inline bool use_dev_mem  = true ; // = true ;

    // hpc functions that depend on framework
    // basic queue wait function
    void wait() ;

    // enqueuing functions
    template<class range_class, class kernel_class>
    void enqueue(range_class ir, kernel_class K);

    // memory allocation
    template<typename data_type>
    data_type *mallocate(unsigned int s1)  ;
    template<typename data_type>
    void deallocate(data_type *Field)   ;

    // copy function
    template<typename data_type>
    void copy(data_type * dest,  data_type * src,  unsigned int size) ;
    
    // get the type of an allocated pointer
    std::string get_ptr_type(const void * ptr) ;

    template<typename DT>
    void send_recv_ghost_row_2D(DT** to_field, DT** from_field, unsigned long sy, unsigned long sx, int tag) ;

    template <class somesubdomainclass>
    void send_recv_ghost_rows(double **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2) ;
    
    template <class somesubdomainclass>
    void send_recv_ghost_rows(float **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2) ;


// derrived functions that use functions from above
// defined in c_hpc.comm.cpp
    // copy functions

    template<typename data_type>
    void copy_2D_from_1D(data_type ** dest, data_type * src,  unsigned int s1, unsigned int s2) ;
    template<typename data_type>
    void copy_1D_from_2D(data_type * dest,  data_type ** src, unsigned int s1, unsigned int s2) ;
    template<typename data_type>
    void copy_2D(data_type ** dest,  data_type ** src, unsigned int s1, unsigned int s2) ;
    template<typename data_type>
    void copy_3D(data_type *** dest,  data_type *** src, unsigned int s1, unsigned int s2, unsigned int s3) ;

    // init functions
    template<typename data_type>
    void init_arr_from_vec(data_type * dest, std::vector<data_type>& src) ;
    template<typename data_type>
    void init_var_from_val(data_type * dest, data_type val) ;

    // print functions
    template<typename data_type>
    void print_array(data_type* dev_arr, unsigned int size, std::ostream& os = std::cout);

    template<typename data_type>
    void write_dev_field2D_as_csv(data_type ** Field, unsigned int sy, unsigned int sx, std::string fpath, data_type ** buffer) ;
    template<typename data_type>
    void write_dev_field3D_as_csv(data_type *** Field, unsigned int sz, unsigned int sy, unsigned int sx, std::string fpath, data_type *** buffer) ;


    // post stage hpc functions that are idependent of framework
    template<typename data_type>
    data_type **mallocate(unsigned int s1, unsigned int s2)  ;
    template<typename data_type>
    data_type ***mallocate(unsigned int s1, unsigned int s2, unsigned int s3)  ;
    template<typename data_type>
    data_type ****mallocate(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4)  ;
    template<typename data_type>
    data_type *****mallocate(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4, unsigned int s5)  ;
    
    // memory deallocation
    template<typename data_type>
    void deallocate(data_type **Field, unsigned int s1)   ;
    template<typename data_type>
    void deallocate(data_type ***Field, unsigned int s1, unsigned int s2)   ;
    template<typename data_type>
    void deallocate(data_type ****Field, unsigned int s1, unsigned int s2, unsigned int s3)   ;
    template<typename data_type>
    void deallocate(data_type *****Field, unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4)   ;
}

namespace hpc::math{

template<typename DT>
DT fabs(DT var){
    if (var <= 0){
        return -var ;
    }else{
        return var ;
    }
}

}



void HPC_Init(int argc, char * args[]) ;

void HPC_Finalize() ;