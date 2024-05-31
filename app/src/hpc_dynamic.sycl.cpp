
#include "hpc.comm.hpp"
#include "hpc.sycl.hpp"

// Declare the static functions first
static void print_relative_sizes(unsigned int num_bytes, std::ostream& os) ;
static void print_aspects(sycl::device d, std::ostream& os) ;
static void print_info(sycl::device d, std::ostream& os) ;

class temp_kernel ;
// the constructors


void HPC_Init(int argc, char * args[])
{
    hpc::use_dev_mem = MicroSim::use_dev_mem ;
    hpc::use_gpu = MicroSim::use_gpu ;
    
    if(hpc::use_gpu){
        hpc::myCmdQueue = sycl::queue(sycl::gpu_selector_v, sycl::property::queue::enable_profiling{});
    }else{
        hpc::myCmdQueue = sycl::queue(sycl::cpu_selector_v, sycl::property::queue::enable_profiling{});
    }

    print_info(hpc::myCmdQueue.get_device(), std::cout) ;
    
    if(hpc::use_dev_mem){
        std::cerr << "\n- INFO!! using device local memory for allocations;\n";
    }else{
        std::cerr << "\n- using shared/standard memory allocations\n";
    }
}


void HPC_Finalize(){
    std::cerr << "\n#  proc["<< hpc::procID <<"] EXIT!\n";
    return ;
}


void hpc::wait()
{
    hpc::myCmdQueue.wait_and_throw() ;
}


template <class range_class, class kernel_class>
void hpc::enqueue(range_class ir, kernel_class K)
{
    hpc::myCmdQueue.submit([&](sycl::handler& h){
            h.parallel_for(ir, K);
    });
}

// 1D memory allocation function
template <typename data_type>
data_type* hpc::mallocate(unsigned int size)
{
    if (hpc::use_dev_mem) {
        return sycl::malloc_device<data_type>(size, hpc::myCmdQueue);
    } else {
        return sycl::malloc_shared<data_type>(size, hpc::myCmdQueue);
    }
}

template <typename data_type>
void hpc::deallocate(data_type *Field)
{
    sycl::free(Field, myCmdQueue);
    Field = nullptr ;
}


template<typename data_type>
void hpc::copy(data_type *dest, data_type *src, unsigned int size)
{
    myCmdQueue.memcpy(dest, src, size*sizeof(data_type));
}

// to get the type of memory allocated
std::string hpc::get_ptr_type(const void *ptr)
{
    auto ptr_type = sycl::get_pointer_type(ptr , hpc::myCmdQueue.get_context() );

    if(ptr_type == sycl::usm::alloc::host){
        return "HOST";
    }else if(ptr_type == sycl::usm::alloc::device){
        return "DEVICE";
    }else if(ptr_type == sycl::usm::alloc::shared){
        return "SHARED";
    }else if(ptr_type == sycl::usm::alloc::unknown){
        return "UNKNOWN";
    }else{
        return "STUPUD" ;
    }
}
template<typename DT>
void hpc::send_recv_ghost_row_2D(DT** to_field, DT** from_field, unsigned long sy, unsigned long sx, int tag){
    return ;
}

template <class somesubdomainclass>
void hpc::send_recv_ghost_rows(double **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2)
{
    return ;
}
template <class somesubdomainclass>
void hpc::send_recv_ghost_rows(float **field, unsigned int size, somesubdomainclass &subDom, int tag1, int tag2)
{
    return ;
}

// define functions from hpc.sycl.hpp

template<typename DT>
SYCL_EXTERNAL void hpc::generate_noise_term( DT * ret, unsigned long noise_offset){
    oneapi::dpl::minstd_rand engine(noise_offset, noise_offset);
    oneapi::dpl::uniform_real_distribution<DT> distr;
    *ret =  distr(engine) ;
}


/// Declare the static functions

void print_relative_sizes(unsigned int num_bytes, std::ostream& os){
    //os  <<"  bytes:         " << std::scientific << std::setprecision(2)
    //    << static_cast<double>( num_bytes ) 
    //    <<"  int32/float :  " << std::scientific << std::setprecision(2)
    //    << static_cast<double>( num_bytes/sizeof(int32_t) )
    //    <<"  int64/double:  " << std::scientific << std::setprecision(2)
    //    << static_cast<double>( num_bytes/sizeof(int64_t) ) ;

    const long long KB = 1024;
    const long long MB = KB * 1024;
    const long long GB = MB * 1024;

    if (num_bytes < MB) {
        double sizeInKB = static_cast<double>(num_bytes) / KB;
        os << "\t- " << std::fixed << std::setprecision(2) << sizeInKB << " KB";
    } else if (num_bytes < GB) {
        double sizeInMB = static_cast<double>(num_bytes) / MB;
        os << "\t- " << std::fixed << std::setprecision(2) << sizeInMB << " MB";
    } else {
        double sizeInGB = static_cast<double>(num_bytes) / GB;
        os << "\t- " << std::fixed << std::setprecision(2) << sizeInGB << " GB";
    }
}


void print_aspects(sycl::device d, std::ostream& os)
{
    os << "- aspects: ";
    if(d.has(sycl::aspect::cpu)){
        os << "  cpu";
    }
    if(d.has(sycl::aspect::gpu)){
        os << "  gpu";
    }
    if(d.has(sycl::aspect::accelerator)){
        os << "  accelerator";
    }
    if(d.has(sycl::aspect::custom)){
        os << "  custom";
    }
    if(d.has(sycl::aspect::emulated)){
        os << "  emulated";
    }
    if(d.has(sycl::aspect::host_debuggable)){
        os << "  host_debuggable";
    }
    if(d.has(sycl::aspect::fp16)){
        os << "  fp16";
    }
    if(d.has(sycl::aspect::fp64)){
        os << "  fp64";
    }
    if(d.has(sycl::aspect::atomic64)){
        os << "  atomic64";
    }
    if(d.has(sycl::aspect::queue_profiling)){
        os << "  queue_profiling";
    }
    if(d.has(sycl::aspect::usm_device_allocations)){
        os << "  usm_device_allocations";
    }
    if(d.has(sycl::aspect::usm_shared_allocations)){
        os << "  usm_shared_allocations";
    }
    if(d.has(sycl::aspect::usm_host_allocations)){
        os << "  usm_host_allocations";
    }
    if(d.has(sycl::aspect::usm_system_allocations)){
        os << "  usm_system_allocations";
    }
    os << "\n";
}

void print_info(sycl::device d, std::ostream& os){
    os << "\n### print_info(sycl::device d)" ;
    uint64_t max_bytes ;

    os  << "\n- name: " 
        << d.get_info<sycl::info::device::name>() 
        <<  "\n- max_compute_units: "
        << d.get_info<sycl::info::device::max_compute_units>() ;
    
    os << "\n- max_mem_alloc_size:";
    max_bytes =  d.get_info<sycl::info::device::max_mem_alloc_size>() ;
    print_relative_sizes(max_bytes, os) ;
    
    os << "\n- global_mem_cache_size:";
    max_bytes =  d.get_info<sycl::info::device::global_mem_cache_size>() ;
    print_relative_sizes(max_bytes, os) ;

    os << "\n- global_mem_size:";
    max_bytes =  d.get_info<sycl::info::device::global_mem_size>() ;
    print_relative_sizes(max_bytes, os) ;

    os << "\n- local_mem_size:";
    max_bytes =  d.get_info<sycl::info::device::local_mem_size>() ;
    print_relative_sizes(max_bytes, os) ;
    os << "\n";

    print_aspects(d, os) ;

}
