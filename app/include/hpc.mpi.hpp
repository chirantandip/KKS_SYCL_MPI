#include "founder.hpp"
#include "hpc.comm.hpp"

#include <mpi.h>

namespace hpc{

MPI_Comm comm ;
MPI_Status status;

typedef unsigned long range3D[3] ;
typedef unsigned long range2D[2] ;


unsigned long top_partner ;
unsigned long bottom_partner ;

template<typename DT>
void generate_noise_term( DT * ret, unsigned long noise_offset) ;

}


