#pragma once

namespace MicroSim_old{

template<typename dt_floating>
class resetArray_kernel
{
public:
    dt_floating **arr;
    long numArr;
    long DIMENSION;
    long sizeX;
    long sizeY;
    long sizeZ;
    resetArray_kernel(
        dt_floating **_arr, long _numArr, long _DIMENSION, long _sizeX, long _sizeY, long _sizeZ)
            :arr(_arr),
            numArr(_numArr),
            DIMENSION(_DIMENSION),
            sizeX(_sizeX),
            sizeY(_sizeY),
            sizeZ(_sizeZ) {}

    template<typename syclidtype>
    void operator() (syclidtype ID) const {
        
    long    i = ID[0],
            j = ID[1],
            k = ID[2];

    long idx = (j + i*sizeY)*sizeZ + k;

    if (i < sizeX && ((j < sizeY && DIMENSION >= 2) || (DIMENSION == 1 && j == 0)) && ((k < sizeZ && DIMENSION == 3) || (DIMENSION < 3 && k == 0)))
    {
        for (long iter = 0; iter < numArr; iter++)
            arr[iter][idx] = 0.0;
    }

    }

};





}