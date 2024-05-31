#pragma once
#include "founder.hpp"
#include "hpc.comm.hpp"

#include<sycl/sycl.hpp>
#include <oneapi/dpl/random>
#include <oneapi/dpl/algorithm>

#include<iostream>

namespace hpc{

    typedef sycl::item<3> item3D ;
    typedef sycl::range<3> range3D ;
    typedef sycl::range<2> range2D ;
    typedef sycl::event event ;

    inline sycl::range<3> iterRange{1,1,1} ;

    inline sycl::queue myCmdQueue ;
    
    template<typename DT>
    SYCL_EXTERNAL void generate_noise_term( DT * ret, unsigned long noise_offset) ;
    
};
