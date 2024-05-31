#include "founder.hpp"
#include "structures_old.hpp"

#include<string>
#include<cstdlib>
#include<cstring>

namespace MicroSim_old{

void assignBufferPointsConditions(int j, int BOUNDARY_LEFT, int BOUNDARY_RIGHT, int BOUNDARY_FRONT, int BOUNDARY_BACK, int BOUNDARY_TOP, int BOUNDARY_BOTTOM,
                                     domainInfo *simDomain, controls *simControls, simParameters *simParams)
{
    simControls->boundary[0][j].type = BOUNDARY_LEFT;
    simControls->boundary[1][j].type = BOUNDARY_RIGHT;
    simControls->boundary[2][j].type = BOUNDARY_FRONT;
    simControls->boundary[3][j].type = BOUNDARY_BACK;
    simControls->boundary[4][j].type = BOUNDARY_TOP;
    simControls->boundary[5][j].type = BOUNDARY_BOTTOM;

    if ((simControls->boundary[0][j].type == 3) || (simControls->boundary[1][j].type == 3) ) {
        BOUNDARY_LEFT    = 3;
        BOUNDARY_RIGHT   = 3;
        simControls->boundary[0][j].type = 3;
        simControls->boundary[1][j].type = 3;
    }
    if ((simControls->boundary[2][j].type == 3) || (simControls->boundary[3][j].type == 3) ) {
        BOUNDARY_FRONT   = 3;
        BOUNDARY_BACK    = 3;
        simControls->boundary[2][j].type = 3;
        simControls->boundary[3][j].type = 3;
    }
    if ((simControls->boundary[4][j].type == 3) || (simControls->boundary[5][j].type == 3) ) {
        BOUNDARY_TOP     = 3;
        BOUNDARY_BOTTOM  = 3;
        simControls->boundary[4][j].type = 3;
        simControls->boundary[5][j].type = 3;
    }

    if (simDomain->DIMENSION == 2) {
        simControls->boundary[4][j].type = 0;
        simControls->boundary[5][j].type = 0;
    }

    int i;

    for (i = 0; i < 6; i++)
    {
        if ((simControls->boundary[0][j].type == 2) || (simControls->boundary[0][j].type == 0))
        {
            fprintf(stdout, "\n\nERROR\n\nDIRICHLET and FREE boundary conditions have not yet been implemented. Please wait for next release. Will default to PERIODIC\n");
        }
    }
    // std::cout << "- Reading boundary conditions\tdone!\n";
}


void initializeBoundaryConditions(char *tmpstr, domainInfo *simDomain, controls *simControls, simParameters *simParams)
{
    char **tmp;
    char *str1, *token;
    char *saveptr1;
    int i;

    int len = 7;

    tmp = (char**)malloc(sizeof(char*)*len);
    for (i = 0; i < len; ++i) {
        tmp[i] = (char*)malloc(sizeof(char)*10);
    }

    for (i = 0, str1 = tmpstr; ; i++, str1 = NULL) {
        token = strtok_r(str1, "{,}", &saveptr1);
        if (token == NULL)
            break;
        strcpy(tmp[i],token);
    }

    int BOUNDARY_LEFT   = atoi(tmp[2]);
    int BOUNDARY_RIGHT  = atoi(tmp[1]);
    int BOUNDARY_FRONT  = atoi(tmp[3]);
    int BOUNDARY_BACK   = atoi(tmp[4]);
    int BOUNDARY_TOP    = atoi(tmp[5]);
    int BOUNDARY_BOTTOM = atoi(tmp[6]);

    if (strcmp(tmp[0], "phi") == 0) {
        assignBufferPointsConditions(0, BOUNDARY_LEFT, BOUNDARY_RIGHT, BOUNDARY_FRONT, BOUNDARY_BACK, BOUNDARY_TOP, BOUNDARY_BOTTOM, simDomain, simControls, simParams);
    }
    if (strcmp(tmp[0], "mu") == 0) {
        assignBufferPointsConditions(1, BOUNDARY_LEFT, BOUNDARY_RIGHT, BOUNDARY_FRONT, BOUNDARY_BACK, BOUNDARY_TOP, BOUNDARY_BOTTOM, simDomain, simControls, simParams);
    }
    if (strcmp(tmp[0], "c") == 0) {
       assignBufferPointsConditions(2, BOUNDARY_LEFT, BOUNDARY_RIGHT, BOUNDARY_FRONT, BOUNDARY_BACK, BOUNDARY_TOP, BOUNDARY_BOTTOM, simDomain, simControls, simParams);
    }
    if (strcmp(tmp[0], "T") == 0) {
        assignBufferPointsConditions(3, BOUNDARY_LEFT, BOUNDARY_RIGHT, BOUNDARY_FRONT, BOUNDARY_BACK, BOUNDARY_TOP, BOUNDARY_BOTTOM, simDomain, simControls, simParams);
    }

    for (i = 0; i < len; ++i) {
        free(tmp[i]);
    }
    free(tmp);
    tmp = NULL;
}

void printBondaryConditions(FILE *fp, domainInfo *simDomain, controls *simControls, simParameters *simParams) {
    char **key, var[6];

    int i, j;

    key = (char**)malloc(sizeof(char*)*6);
    for (i = 0; i < 6; ++i) {
        key[i] = (char*)malloc(sizeof(char)*10);
    }

    char Scalars[4][20] = {"phi", "mu", "c", "T"};

    for (j = 0; j < 3; j++) {
        sprintf(key[0], "BOUNDARY_LEFT[%s]",   Scalars[j]);
        sprintf(key[1], "BOUNDARY_RIGHT[%s]",  Scalars[j]);
        sprintf(key[2], "BOUNDARY_FRONT[%s]",  Scalars[j]);
        sprintf(key[3], "BOUNDARY_BACK[%s]",   Scalars[j]);
        sprintf(key[4], "BOUNDARY_TOP[%s]",    Scalars[j]);
        sprintf(key[5], "BOUNDARY_BOTTOM[%s]", Scalars[j]);

        var[0] = simControls->boundary[0][j].type;
        var[1] = simControls->boundary[1][j].type;
        var[2] = simControls->boundary[2][j].type;
        var[3] = simControls->boundary[3][j].type;
        var[4] = simControls->boundary[4][j].type;
        var[5] = simControls->boundary[5][j].type;

        for (i=0 ; i<6; i++) {
            if (var[i] == 0) {
                fprintf(fp, "%s = %s\n", key[i], "FREE");
                fprintf(fp,"\n");
                fprintf(fp, "DIRICHLET and FREE boundary conditions have not yet been implemented. Please wait for next release. Will default to PERIODIC\n");
            }
            if (var[i] == 1) {
                fprintf(fp, "%s = %s\n", key[i], "NEUMANN");
                fprintf(fp,"\n");
            }
            if (var[i] == 2) {
                fprintf(fp, "%s = %s\n", key[i], "DIRICHLET");
                fprintf(fp,"\n");
                fprintf(fp, "DIRICHLET and FREE boundary conditions have not yet been implemented. Please wait for next release. Will default to PERIODIC\n");
            }
            if (var[i] == 3) {
                fprintf(fp, "%s = %s\n", key[i], "PERIODIC");
                fprintf(fp,"\n");

            }
        }
    }
    for (i = 0; i < 6; ++i) {
        free(key[i]);
    }
    free(key);
    key = NULL;
}

void printBondaryConditions(std::ostream& os, controls *simControls) {

    os << "\n### printBondaryConditions\n" ;

    char **key, var[6];
    int i, j;
    key = new char*[6];
    for (i = 0; i < 6; ++i) {
        key[i] = new char[10];
    }
    char Scalars[4][20] = {"phi", "mu", "c", "T"};
    for (j = 0; j < 3; j++) {
        sprintf(key[0], "BOUNDARY_LEFT[%s]",   Scalars[j]);
        sprintf(key[1], "BOUNDARY_RIGHT[%s]",  Scalars[j]);
        sprintf(key[2], "BOUNDARY_FRONT[%s]",  Scalars[j]);
        sprintf(key[3], "BOUNDARY_BACK[%s]",   Scalars[j]);
        sprintf(key[4], "BOUNDARY_TOP[%s]",    Scalars[j]);
        sprintf(key[5], "BOUNDARY_BOTTOM[%s]", Scalars[j]);

        var[0] = simControls->boundary[0][j].type;
        var[1] = simControls->boundary[1][j].type;
        var[2] = simControls->boundary[2][j].type;
        var[3] = simControls->boundary[3][j].type;
        var[4] = simControls->boundary[4][j].type;
        var[5] = simControls->boundary[5][j].type;

        for (i = 0; i < 6; i++) {
            if (var[i] == 0) {
                os << key[i] << " = FREE" << std::endl;
                os << "DIRICHLET and FREE boundary conditions have not yet been implemented. Please wait for next release. Will default to PERIODIC" << std::endl;
            }
            if (var[i] == 1) {
                os << key[i] << " = NEUMANN" << std::endl;
            }
            if (var[i] == 2) {
                os << key[i] << " = DIRICHLET" << std::endl;
                os << "DIRICHLET and FREE boundary conditions have not yet been implemented. Please wait for next release. Will default to PERIODIC" << std::endl;
            }
            if (var[i] == 3) {
                os << key[i] << " = PERIODIC" << std::endl;
            }
        }
    }

    for (i = 0; i < 6; ++i) {
        delete[] key[i];
    }
    delete[] key;
    key = NULL;

    os << "\n### printBondaryConditions done!" ;

    os.flush();
}


void readBoundaryConditions(domainInfo *simDomain, controls *simControls, simParameters *simParams, std::string filename)
{

    for (int i = 0; i < 6; i++)
    {
        simControls->boundary[i] = (bc_scalars*)malloc(4*sizeof(*simControls->boundary[i])); //4=Number of scalar fields
    }

    FILE *fr;
    fr = fopen(filename.c_str(), "rt") ;

    char tempbuff[1000];
    //char outfile[100];
    char tmpstr1[200];
    char tmpstr2[200];

    while (fgets(tempbuff, 1000, fr))
    {
        sscanf(tempbuff,"%100s = %100[^;];", tmpstr1, tmpstr2);
        if (tmpstr1[0] != '#')
        {
            if ((strcmp(tmpstr1, "BOUNDARY") == 0) && (simDomain->numPhases > 0))
            {
                initializeBoundaryConditions(tmpstr2, simDomain, simControls, simParams);
            }
            else if ((strcmp(tmpstr1, "BOUNDARY_VALUE") == 0) && (simDomain->numPhases > 0))
            {
                //initialize_boundary_points_values(tmpstr2);
            }
        }
    }

    fclose(fr);


    //printBondaryConditions(fp, simDomain, simControls, simParams);

}

}