#include "founder.hpp"
#include "hpc.comm.hpp"
#include "hpc.mpi.hpp"
#include <mpi.h>
#include <random>
#include <algorithm>
#include <cstring>

void HPC_Init(int argc, char * args[])
{
    hpc::use_dev_mem = false ;
    hpc::use_gpu = false ;
    
    MPI_Init(&argc, &args);
    hpc::comm = MPI_COMM_WORLD ;

    MPI_Comm_size(hpc::comm, &hpc::numProcs);
    MPI_Comm_rank(hpc::comm, &hpc::procID);

    hpc::top_partner    = hpc::procID == 0      ? MPI_PROC_NULL : hpc::procID - 1 ;
    hpc::bottom_partner = hpc::procID == hpc::numProcs-1 ? MPI_PROC_NULL : hpc::procID + 1 ;

    std::cout << "\n- MPI Initialized! procID=" << hpc::procID << "\n" ;

}

void HPC_Finalize(){
    std::cerr << "\n#  proc["<< hpc::procID <<"] EXIT!\n";
    MPI_Finalize() ;
}


void hpc::wait()
{
    MPI_Barrier(hpc::comm) ;
}

template <class range_class, class kernel_class>
void hpc::enqueue(range_class ir, kernel_class K)
{
    unsigned long id[3], i, j, k;
    
    for(i = 0; i<ir[0]; i++){
        for(j = 0; j<ir[1]; j++){
            for(k = 0; k<ir[2]; k++){
                id[0] = i ;
                id[1] = j ;
                id[2] = k ;
                K(id) ;
            }
        }
    }
}

// 1D memory allocation function
template <typename data_type>
data_type* hpc::mallocate(unsigned int size)
{
    return new data_type[size] ;
}

// 1D memory allocation function
template <typename data_type>
void hpc::deallocate(data_type *Field)
{
    delete [] Field ;
}


template<typename data_type>
void hpc::copy(data_type *dest, data_type *src, unsigned int size)
{
    //std::copy(src, src + size, dest);
    std::memcpy(dest, src, size*sizeof(data_type)) ;
}

std::string hpc::get_ptr_type(const void *ptr)
{
    return "UNKNOWN" ;
}

template<typename DT>
void hpc::send_recv_ghost_row_2D(DT** send_field, DT** recv_field, unsigned long sy, unsigned long sx, int tag){

}

template< >
void hpc::send_recv_ghost_row_2D(float** send_field, float** recv_field, unsigned long sy, unsigned long sx, int tag)
{
    int TAG1 = 2*tag ;
    int TAG2 = TAG1+1 ;
    static int err ;
    err = MPI_Send( send_field[1],    sx, MPI_FLOAT,
                    hpc::top_partner,    TAG1, MPI_COMM_WORLD) ;
    err = MPI_Send( send_field[sy-2], sx, MPI_FLOAT,
                    hpc::bottom_partner, TAG2, MPI_COMM_WORLD) ;

    err = MPI_Recv( recv_field[0],    sx, MPI_FLOAT,
                    hpc::top_partner,    TAG2, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
    err = MPI_Recv( recv_field[sy-1], sx, MPI_FLOAT,
                    hpc::bottom_partner, TAG1, MPI_COMM_WORLD, MPI_STATUS_IGNORE) ;
    err = MPI_Send(send_field, sx, MPI_FLOAT, top_partner, TAG1, MPI_COMM_WORLD);
    
    if (err != MPI_SUCCESS) {
        char error_string[MPI_MAX_ERROR_STRING];
        int length_of_error_string;
        MPI_Error_string(err, error_string, &length_of_error_string);
        std::cerr << "\n\n**ERROR** Error occurred during MPI_Send: " << error_string << std::endl;
    }
}


template <class somesubdomainclass>
void hpc::send_recv_ghost_rows(double **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2)
{
    for (unsigned int i = 0; i < size; i++)
    {
        MPI_Sendrecv(field[i]+subDom.shiftPointer, subDom.shiftPointer, MPI_DOUBLE, subDom.nbBack, tag1,
                        field[i]-subDom.shiftPointer+subDom.numCompCells, subDom.shiftPointer, MPI_DOUBLE, subDom.nbFront, tag1, hpc::comm, MPI_STATUS_IGNORE);

        MPI_Sendrecv(field[i]+subDom.numCompCells-2*subDom.shiftPointer, subDom.shiftPointer, MPI_DOUBLE, subDom.nbFront, tag2, field[i], subDom.shiftPointer, MPI_DOUBLE, subDom.nbBack, tag2, hpc::comm, MPI_STATUS_IGNORE);
    }
}

template <class somesubdomainclass>
void hpc::send_recv_ghost_rows(float **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2)
{
    for (int i = 0; i < size; i++)
    {
        MPI_Sendrecv(field[i]+subDom.shiftPointer, subDom.shiftPointer, MPI_FLOAT, subDom.nbBack, tag1,
                        field[i]-subDom.shiftPointer+subDom.numCompCells, subDom.shiftPointer, MPI_FLOAT, subDom.nbFront, tag1, hpc::comm, MPI_STATUS_IGNORE);

        MPI_Sendrecv(field[i]+subDom.numCompCells-2*subDom.shiftPointer, subDom.shiftPointer, MPI_FLOAT, subDom.nbFront, tag2, field[i], subDom.shiftPointer, MPI_FLOAT, subDom.nbBack, tag2, hpc::comm, MPI_STATUS_IGNORE);
    }
}




template<typename DT>
void hpc::generate_noise_term( DT * ret, unsigned long noise_offset){
    static std::random_device rd;
    static std::default_random_engine generator(rd());
    static std::uniform_real_distribution<DT> distribution(0.0, 1.0);
    *ret = distribution(generator);
}
