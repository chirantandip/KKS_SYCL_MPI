#include "utility.hpp"


double* utility::mallocate_1D(unsigned int s1)
{
    double* Field = new double[s1];
    return Field ;
}
    

double** utility::mallocate_2D(unsigned int s1, unsigned int s2)
{
    double** Field = new double*[s1];
    for (unsigned int i = 0; i < s1; i++) {
        Field[i] = new double[s2];
    }
    return Field ;
}

double*** utility::mallocate_3D(unsigned int s1, unsigned int s2, unsigned int s3)
{
    unsigned int i, j ;
    double*** Field = new double**[s1];
    for (i = 0; i < s1; i++) {
        Field[i] = new double*[s2];
        for (j = 0; j < s2; j++) {
            Field[i][j] = new double[s3];
        }
    }
    return Field ;
}

double**** utility::mallocate_4D(unsigned int s1, unsigned int s2, unsigned int s3, unsigned int s4)
{
    unsigned int i, j, k ;
    double**** Field = new double***[s1];
    for (i = 0; i < s1; i++) {
        Field[i] = new double**[s2];
        for (j = 0; j < s2; j++) {
            Field[i][j] = new double*[s3];
            for (k = 0; k < s3; k++) {
                Field[i][j][k] = new double[s4];
            }
        }
    }
    return Field ;
}


void utility::deallocate_1D(double*& Field)
{   
    delete[] Field;
}

void utility::deallocate_2D(double**& Field, unsigned int s1)
{   
    unsigned int i;
    for (i = 0; i < s1; i++) {
        delete[] Field[i];
    }
    delete[] Field;
}

void utility::deallocate_3D(double***& Field, unsigned int s1, unsigned int s2)
{
    unsigned int i,j;
    for (i = 0; i < s1; i++) {
        for (j = 0; j < s2; j++) {
            delete[] Field[i][j];
        }
        delete[] Field[i];
    }
    delete[] Field;
}

void utility::deallocate_4D(double****& Field, unsigned int s1, unsigned int s2, unsigned int s3)
{
    unsigned int i, j, k;
    for (i = 0; i < s1; i++) {
        for (j = 0; j < s2; j++) {
            for (k = 0; k < s3; k++) {
                delete[] Field[i][j][k];
            }
            delete[] Field[i][j];
        }
        delete[] Field[i];
    }
    delete[] Field;
}