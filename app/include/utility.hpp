#pragma once

// the utility function namespace

namespace utility{

double* mallocate_1D(unsigned int s1) ;
double** mallocate_2D(unsigned int s1, unsigned int s2) ;
double*** mallocate_3D(unsigned int s1, unsigned int s2, unsigned int s3) ;
double**** mallocate_4D(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4) ;

void deallocate_1D(double*& Field) ;
void deallocate_2D(double**& Field, unsigned int s1) ;
void deallocate_3D(double***& Field, unsigned int s1, unsigned int s2) ;
void deallocate_4D(double****& Field, unsigned int s1, unsigned int s2, unsigned int s3) ;

}// end of namespace