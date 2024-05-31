#include "hpc.comm.hpp"
#include "io.hpp"

// the common copy functions that depend on framework specific 1d array copy function

template <typename data_type>
void hpc::copy_2D_from_1D(data_type **dest, data_type *src, unsigned int s1, unsigned int s2)
{
    for(unsigned int i=0; i<s1;i++){
        hpc::copy(dest[i], src + i*s2, s2);
    }
}

template<typename data_type>
void hpc::copy_1D_from_2D(data_type *dest, data_type **src, unsigned int s1, unsigned int s2)
{
    for(unsigned int i=0; i<s1;i++){
        hpc::copy(dest+i*s2, src[i], s2);
    }
}

template <typename data_type>
void hpc::copy_2D(data_type **dest, data_type **src, unsigned int s1, unsigned int s2)
{
    for(unsigned int i = 0 ;  i < s1 ; i++){
        hpc::copy(dest[i], src[i], s2) ;
    }
}

template <typename data_type>
void hpc::copy_3D(data_type ***dest, data_type ***src, unsigned int s1, unsigned int s2, unsigned int s3)
{
    for(unsigned int j = 0 ;  j < s1 ; j++){
    for(unsigned int i = 0 ;  i < s2 ; i++){
        hpc::copy(dest[j][i], src[j][i], s3) ;
    }
    }
}


/// print arrays that are allocated on device

template<typename data_type>
void hpc::print_array(data_type *dev_arr, unsigned int size,  std::ostream &os)
{
    data_type * tmp = new data_type[size];
    hpc::copy(tmp, dev_arr, size) ;
    hpc::wait() ;
    os << "{" ;
    for(unsigned int i = 0 ; i < size; i++){
        os << tmp[i] ;
        if(i!=size-1){
            os << ", " ;
        }
    }
    os << "};";
}

template <typename data_type>
void hpc::write_dev_field3D_as_csv(data_type *** Field, unsigned int sz, unsigned int sy, unsigned int sx, std::string fpath, data_type *** buffer)
{
    hpc::copy_3D(buffer, Field, sz, sy, sx) ;
    io::write_field3D_as_csv(buffer, sz, sy, sx, fpath) ;
}

template <typename data_type>
void hpc::write_dev_field2D_as_csv(data_type ** Field, unsigned int sy, unsigned int sx, std::string fpath, data_type ** buffer)
{
    hpc::copy_3D(&buffer, &Field, 1, sy, sx) ;
    io::write_field2D_as_csv(buffer, sy, sx, fpath) ;
}


/**
 * The higher dimentional memory allocation functions
*/

template <typename data_type>
data_type **hpc::mallocate(unsigned int s1, unsigned int s2)
{
    data_type** tmp = nullptr ;
    tmp = hpc::mallocate<data_type*>(s1) ;
    for(unsigned int i = 0; i<s1 ;i++){
        tmp[i] = hpc::mallocate<data_type>(s2) ;
    }
    return tmp;
}

template <typename data_type>
data_type ***hpc::mallocate(unsigned int s1, unsigned int s2, unsigned int s3)
{
    data_type*** tmp = nullptr ;
    tmp = hpc::mallocate<data_type**>(s1) ;
    for(unsigned int i = 0; i<s1 ;i++){
        tmp[i] = hpc::mallocate<data_type>(s2, s3) ;
    }
    return tmp;
}

template <typename data_type>
data_type ****hpc::mallocate(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4)
{
    data_type**** tmp = nullptr ;
    tmp = hpc::mallocate<data_type***>(s1) ;
    for(unsigned int i = 0; i<s1 ;i++){
        tmp[i] = hpc::mallocate<data_type>(s2, s3, s4) ;
    }
    return tmp;
}

template <typename data_type>
data_type *****hpc::mallocate(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4, unsigned int s5)
{
    data_type***** tmp = nullptr ;
    tmp = hpc::mallocate<data_type****>(s1) ;
    for(unsigned int i = 0; i<s1 ;i++){
        tmp[i] = hpc::mallocate<data_type>(s2, s3, s4, s5) ;
    }
    return tmp;
}

/**
 * The higher dimentional memory deallocation functions
*/

template <typename data_type>
void hpc::deallocate(data_type **Field, unsigned int s1)
{
    for(unsigned int i=0 ; i<s1; i++){
        deallocate(Field[i]) ;
    }
    deallocate(Field) ;
    Field = nullptr ;
}

template <typename data_type>
void hpc::deallocate(data_type ***Field, unsigned int s1, unsigned int s2)
{
    for(unsigned int i=0 ; i<s1; i++){
        deallocate(Field[i], s2) ;
    }
    deallocate(Field) ;
    Field = nullptr ;
}

template <typename data_type>
void hpc::deallocate(data_type ****Field, unsigned int s1, unsigned int s2, unsigned int s3)
{
    for(unsigned int i=0 ; i<s1; i++){
        deallocate(Field[i], s2, s3) ;
    }
    deallocate(Field) ;
    Field = nullptr ;
}

template <typename data_type>
void hpc::deallocate(data_type *****Field, unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4)
{
    for(unsigned int i=0 ; i<s1; i++){
        deallocate(Field[i], s2, s3, s4) ;
    }
    deallocate(Field) ;
    Field = nullptr ;
}



template <typename data_type>
void hpc::init_arr_from_vec(data_type *dest, std::vector<data_type> &src)
{
    dest = hpc::mallocate<data_type>(src.size()) ;
    hpc::copy(dest, src.data(), src.size());
}

template<typename data_type>
void hpc::init_var_from_val(data_type * dest, data_type val)
{
    dest = hpc::mallocate<data_type>(1) ;
    hpc::copy(dest, val, 1) ;
}


