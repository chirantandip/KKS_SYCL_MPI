#include "founder.hpp"
#include <string>
#include "structures_old.hpp"

namespace MicroSim_old{

template<typename data_type>
void fillCylinder(data_type *phi, cylinder Cylinder, domainInfo simDomain, subdomainInfo subdomain)
{
    long phaseStep = subdomain.numCompCells;
    long index;
    long xG, yG;     // Global coordinates
    long x, y, z;        // Local coordinates

    data_type sum = 0.0;

    for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
    {
        for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
        {
            for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
            {
                index = x*subdomain.xStep + y*subdomain.yStep + z;

                // Computing global coordinates
                xG = subdomain.xS + x - subdomain.xS_r;
                yG = subdomain.yS + y - subdomain.yS_r;
                // zG = subdomain.zS + z - subdomain.zS_r;

                if (Cylinder.phase != simDomain.numPhases-1)
                {
                    // Circle (cylinder) interior/exterior check
                    if ((Cylinder.xC - xG)*(Cylinder.xC - xG)
                        + (Cylinder.yC - yG)*(Cylinder.yC - yG)
                        <= Cylinder.radius*Cylinder.radius)
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            if (i == Cylinder.phase)
                                phi[i*phaseStep + index] = 1.0;
                            else
                                phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 0.0;
                    }
                    else
                    {
                        if (phi[Cylinder.phase*phaseStep + index] != 1.0)
                            phi[Cylinder.phase*phaseStep + index] = 0.0;
                    }
                }
                else
                {
                    sum = 0.0;
                    for (long i = 0; i < simDomain.numPhases-1; i++)
                    {
                        sum += phi[i*phaseStep + index];
                    }
                    if (sum <= 1.0 && sum >= 0.0)
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0 - sum;
                    else
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0;
                    }
                }
            }
        }
    }
}

template<typename data_type>
void fillSphere(data_type *phi, sphere Sphere, domainInfo simDomain, subdomainInfo subdomain)
{
    long phaseStep = subdomain.numCompCells;
    long index;
    long xG, yG, zG;    // Global coordinates
    long x, y, z;       // Local coordinates

    data_type sum = 0.0;

    for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
    {
        for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
        {
            for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
            {
                index = x*subdomain.xStep + y*subdomain.yStep + z;

                // Computing global coordinates
                xG = subdomain.xS + x - subdomain.xS_r;
                yG = subdomain.yS + y - subdomain.yS_r;
                zG = subdomain.zS + z - subdomain.zS_r;

                if (Sphere.phase != simDomain.numPhases-1)
                {
                    // Sphere interior/exterior check
                    if ((Sphere.xC - xG)*(Sphere.xC - xG)
                        + (Sphere.yC - yG)*(Sphere.yC - yG)
                        + (Sphere.zC - zG)*(Sphere.zC - zG)
                        <= Sphere.radius*Sphere.radius)
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            if (i == Sphere.phase)
                                phi[i*phaseStep + index] = 1.0;
                            else
                                phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 0.0;
                    }
                    else
                    {
                        if (phi[Sphere.phase*phaseStep + index] != 1.0)
                            phi[Sphere.phase*phaseStep + index] = 0.0;
                    }
                }
                else
                {
                    sum = 0.0;
                    for (long i = 0; i < simDomain.numPhases-1; i++)
                    {
                        sum += phi[i*phaseStep + index];
                    }
                    if (sum <= 1.0 && sum >= 0.0)
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0 - sum;
                    else
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0;
                    }
                }
            }
        }
    }
}

template<typename data_type>
void fillCube(data_type *phi, cube Cube, domainInfo simDomain, subdomainInfo subdomain)
{
    long phaseStep = subdomain.numCompCells;
    long index;
    long xG, yG, zG;     // Global coordinates

    long x, y, z;

    data_type sum = 0.0;

    for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
    {
        for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
        {
            for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
            {
                index = x*subdomain.xStep + y*subdomain.yStep + z;

                // Computing global coordinates
                xG = subdomain.xS + x - subdomain.xS_r;
                yG = subdomain.yS + y - subdomain.yS_r;
                zG = subdomain.zS + z - subdomain.zS_r;

                if (Cube.phase != simDomain.numPhases-1)
                {
                    // Circle (cylinder) interior/exterior check
                    if (Cube.xS <= xG && Cube.xE >= xG && Cube.yS <= yG && Cube.yE >= yG && Cube.zS <= zG && Cube.zE >= zG)
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            if (i == Cube.phase)
                                phi[i*phaseStep + index] = 1.0;
                            else
                                phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 0.0;
                    }
                    else
                    {
                        if (phi[Cube.phase*phaseStep + index] != 1.0)
                            phi[Cube.phase*phaseStep + index] = 0.0;
                    }
                }
                else
                {
                    sum = 0.0;
                    for (long i = 0; i < simDomain.numPhases-1; i++)
                    {
                        sum += phi[i*phaseStep + index];
                    }
                    if (sum <= 1.0 && sum >= 0.0)
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0 - sum;
                    else
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0;
                    }
                }
            }
        }
    }
}

template<typename data_type>
void fillEllipse(data_type *phi, ellipse Ellipse, domainInfo simDomain, subdomainInfo subdomain)
{
    long phaseStep = subdomain.numCompCells;
    long index;
    long xG, yG, zG;     // Global coordinates

    long x, y, z;

    data_type sum = 0.0;

    for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
    {
        for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
        {
            for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
            {
                index = x*subdomain.xStep + y*subdomain.yStep + z;

                // Computing global coordinates
                xG = subdomain.xS + x - subdomain.xS_r;
                yG = subdomain.yS + y - subdomain.yS_r;
                zG = subdomain.zS + z - subdomain.zS_r;

                if (Ellipse.phase != simDomain.numPhases-1)
                {
                    // Sphere interior/exterior check
                    if ((Ellipse.xC - xG)*(Ellipse.xC - xG)
                        + (Ellipse.yC - yG)*(Ellipse.yC - yG)
                        + (Ellipse.zC - zG)*(Ellipse.zC - zG)
                        <= Ellipse.major_axis*Ellipse.major_axis)
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            if (i == Ellipse.phase)
                                phi[i*phaseStep + index] = 1.0;
                            else
                                phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 0.0;
                    }
                    else
                    {
                        if (phi[Ellipse.phase*phaseStep + index] != 1.0)
                            phi[Ellipse.phase*phaseStep + index] = 0.0;
                    }
                }
                else
                {
                    sum = 0.0;
                    for (long i = 0; i < simDomain.numPhases-1; i++)
                    {
                        sum += phi[i*phaseStep + index];
                    }
                    if (sum <= 1.0 && sum >= 0.0)
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0 - sum;
                    else
                    {
                        for (long i = 0; i < simDomain.numPhases-1; i++)
                        {
                            phi[i*phaseStep + index] = 0.0;
                        }
                        phi[(simDomain.numPhases-1)*phaseStep + index] = 1.0;
                    }
                }
            }
        }
    }
}

template<typename data_type>
void fillComposition(data_type *phi, data_type *comp, domainInfo simDomain, subdomainInfo subdomain, double ***ceq, double ***cfill)
{
    long index;
    long PHASE_FILLED = 0;
    long step = subdomain.numCompCells;
    long x, y, z;

    for (x = subdomain.xS_r; x < subdomain.xE_r; x++)
    {
        for (y = subdomain.yS_r; y < subdomain.yE_r; y++)
        {
            for (z = subdomain.zS_r; z < subdomain.zE_r; z++)
            {
                index = x*subdomain.xStep + y*subdomain.yStep + z;

                PHASE_FILLED = 0;

                for (long a = 0; a < simDomain.numPhases-1; a++)
                {
                    if (phi[a*step+index] == 1.0)
                    {
                        for (long b = 0; b < simDomain.numComponents-1; b++)
                        {
                            comp[b*step + index] = ceq[a][a][b];
                        }

                        PHASE_FILLED = 1;
                        break;
                    }
                }

                if (!PHASE_FILLED)
                {
                    for (long b = 0; b < simDomain.numComponents-1; b++)
                        comp[b*step + index] = cfill[simDomain.numPhases-1][simDomain.numPhases-1][b];
                }
            }
        }
    }
}


template<typename data_type>
void fillDomain(domainInfo simDomain, subdomainInfo subdomain, simParameters simParams, data_type *phi, data_type *comp, fillParameters *fill)
{

    // Creating pointers for every filling type
    // This enables dynamic creation of filling objects
    sphere *Sphere;
    cylinder *Cylinder;
    cube *Cube;
    //ellipse *Ellipse;

    // Maximum number of random filling-generation attempts
    long numTrials = 1e5;

    for (long i = 0; i < fill->countFill; i++)
    {
        if (fill->fillType[i] == FILLCYLINDER)
        {
            Cylinder = (cylinder*)malloc(sizeof(cylinder));

            Cylinder->xC = fill->xC[i];
            Cylinder->yC = fill->yC[i];
            Cylinder->radius = fill->radius[i];
            Cylinder->phase = fill->phase[i];
            Cylinder->zS = fill->zS[i];
            Cylinder->zE = fill->zE[i];

            if (Cylinder->phase < simDomain.numPhases)
            {
                fillCylinder(phi, *Cylinder, simDomain, subdomain);
                Cylinder->phase = simDomain.numPhases-1;
                fillCylinder(phi, *Cylinder, simDomain, subdomain);
            }

            free(Cylinder);
        }

        else if (fill->fillType[i] == FILLSPHERE)
        {
            Sphere = (sphere*)malloc(sizeof(sphere));

            Sphere->xC = fill->xC[i];
            Sphere->yC = fill->yC[i];
            Sphere->zC = fill->zC[i];
            Sphere->radius = fill->radius[i];
            Sphere->phase = fill->phase[i];

            if (Sphere->phase < simDomain.numPhases)
            {
                fillSphere(phi, *Sphere, simDomain, subdomain);
                Sphere->phase = simDomain.numPhases-1;
                fillSphere(phi, *Sphere, simDomain, subdomain);
            }
            free(Sphere);
        }

        else if (fill->fillType[i] == FILLCUBE)
        {
            Cube = (cube*)malloc(sizeof(cube));

            Cube->xS = fill->xS[i];
            Cube->xE = fill->xE[i];
            Cube->yS = fill->yS[i];
            Cube->yE = fill->yE[i];
            Cube->zS = fill->zS[i];
            Cube->zE = fill->zE[i];
            Cube->phase = fill->phase[i];

            if (Cube->phase < simDomain.numPhases)
            {
                fillCube(phi, *Cube, simDomain, subdomain);
                Cube->phase = simDomain.numPhases-1;
                fillCube(phi, *Cube, simDomain, subdomain);
            }
            free(Cube);
        }

        else if (fill->fillType[i] == FILLCYLINDERRANDOM)
        {
            double volParticle = (double)(fill->radius[i]*fill->radius[i])*M_PI;
            double volume      = (double)(simDomain.MESH_X*simDomain.MESH_Y);
            long numParticles   =  ceil(volume*fill->volFrac[i] / volParticle);

            simParams.SEED = rand();

            srand48(simParams.SEED);

            Cylinder = (cylinder*)malloc(sizeof(cylinder) * numParticles);

            long count = 0;

            for (long k = 0; k < numTrials; k++)
            {
                Cylinder[count].radius = (double)fill->radius[i]*(1.0 + (drand48() - 0.5)*fill->radVar[i]);

                long distP, distM;

                // Get x-center at an adequate distance from the domain edge
                // This is done to prevent particles from coming too close as a result of the periodic B.C.
                do
                {
                    Cylinder[count].xC = simDomain.MESH_X*drand48();
                    distP = Cylinder[count].xC + Cylinder[count].radius;
                    distM = Cylinder[count].xC - Cylinder[count].radius;
                } while (!((distP < simDomain.MESH_X-1 - (fill->shieldDist[i]/2)) && (distM > fill->shieldDist[i]/2)));

                // Get y-center
                do
                {
                    Cylinder[count].yC = simDomain.MESH_Y*drand48();
                    distP = Cylinder[count].yC + Cylinder[count].radius;
                    distM = Cylinder[count].yC - Cylinder[count].radius;
                } while (!((distP < simDomain.MESH_Y-1 - (fill->shieldDist[i]/2)) && (distM > fill->shieldDist[i]/2)));

                // Force cylinder to span the entire z-axis in the domain
                Cylinder[count].zS = 0;
                Cylinder[count].zE = simDomain.MESH_Z - 1;

                Cylinder[count].phase = fill->phase[i];

                long j = 0;
                long distance, minDist;

                // Checking overlap with previously filled particles
                while (j < count)
                {
                    distance = (Cylinder[count].xC - Cylinder[j].xC)*(Cylinder[count].xC - Cylinder[j].xC)
                    + (Cylinder[count].yC - Cylinder[j].yC)*(Cylinder[count].yC - Cylinder[j].yC);

                    minDist  = ((Cylinder[count].radius + Cylinder[j].radius)*(1.0 + 0.5*fill->shieldDist[i]))
                    * ((Cylinder[count].radius + Cylinder[j].radius)*(1.0 + 0.5*fill->shieldDist[i]));

                    if (distance < minDist)
                        break;

                    j++;
                }

                if (j == count)
                {
                    if (Cylinder[count].phase < simDomain.numPhases)
                    {
                        fillCylinder(phi, Cylinder[count], simDomain, subdomain);
                        Cylinder[count].phase = simDomain.numPhases-1;
                        fillCylinder(phi, Cylinder[count], simDomain, subdomain);
                    }
                    count++;
                }

                if (count >= numParticles)
                    break;
            }

            free(Cylinder);
        }

        else if (fill->fillType[i] == FILLSPHERERANDOM)
        {
            double volParticle = (double)(fill->radius[i]*fill->radius[i]*fill->radius[i])*4.0*M_PI/3.0;
            double volume      = (double)(simDomain.MESH_X*simDomain.MESH_Y*simDomain.MESH_Z);
            long numParticles   =  ceil(volume*fill->volFrac[i] / volParticle);

            simParams.SEED = rand();

            srand48(simParams.SEED);

            Sphere = (sphere*)malloc(sizeof(sphere) * numParticles);

            long count = 0;

            for (long k = 0; k < numTrials; k++)
            {
                Sphere[count].radius = (double)fill->radius[i]*(1.0 + (drand48() - 0.5)*fill->radVar[i]/100.0);

                long distP, distM;

                // Get x-center at an adequate distance from the domain edge
                // This is done to prevent particles from coming too close as a result of the periodic B.C.
                do
                {
                    Sphere[count].xC = simDomain.MESH_X*drand48();
                    distP = Sphere[count].xC + Sphere[count].radius;
                    distM = Sphere[count].xC - Sphere[count].radius;
                } while (!((distP < simDomain.MESH_X-1 - (fill->shieldDist[i]/2)) && (distM > fill->shieldDist[i]/2)));

                // Get y-center
                do
                {
                    Sphere[count].yC = simDomain.MESH_Y*drand48();
                    distP = Sphere[count].yC + Sphere[count].radius;
                    distM = Sphere[count].yC - Sphere[count].radius;
                } while (!((distP < simDomain.MESH_Y-1 - (fill->shieldDist[i]/2)) && (distM > fill->shieldDist[i]/2)));

                // Get z-center
                do
                {
                    Sphere[count].zC = simDomain.MESH_Z*drand48();
                    distP = Sphere[count].zC + Sphere[count].radius;
                    distM = Sphere[count].zC - Sphere[count].radius;
                } while (!((distP < simDomain.MESH_Z-1 - (fill->shieldDist[i]/2)) && (distM > fill->shieldDist[i]/2)));

                Sphere[count].phase = fill->phase[i];

                long j = 0;
                long distance, minDist;

                // Checking overlap with previously filled particles
                while (j < count)
                {
                    distance = (Sphere[count].xC - Sphere[j].xC)*(Sphere[count].xC - Sphere[j].xC)
                    + (Sphere[count].yC - Sphere[j].yC)*(Sphere[count].yC - Sphere[j].yC)
                    + (Sphere[count].zC - Sphere[j].zC)*(Sphere[count].zC - Sphere[j].zC);

                    minDist  = ((fill->shieldDist[i] + 1.0)*(Sphere[count].radius + Sphere[j].radius))
                    * ((fill->shieldDist[i] + 1.0)*(Sphere[count].radius + Sphere[j].radius));

                    if (distance < minDist)
                        break;

                    j++;
                }

                if (j == count)
                {
                    if (Sphere[count].phase < simDomain.numPhases)
                    {
                        fillSphere(phi, Sphere[count], simDomain, subdomain);
                        Sphere[count].phase = simDomain.numPhases-1;
                        fillSphere(phi, Sphere[count], simDomain, subdomain);
                    }
                    count++;
                }

                if (count >= numParticles)
                    break;
            }

            free(Sphere);
        }
        else
        {
            printf("Invalid filling parameters. Please check your filling file\n");
        }
    }

    fillComposition(phi, comp, simDomain, subdomain, simParams.ceq_host, simParams.cfill_host);

    // The following were allocated in fill_domain.c
    free(fill->fillType);
    free(fill->xC);
    free(fill->yC);
    free(fill->zC);
    free(fill->xS);
    free(fill->xE);
    free(fill->yS);
    free(fill->yE);
    free(fill->zS);
    free(fill->zE);
    free(fill->radius);
    free(fill->phase);
    free(fill->major_axis);
    free(fill->eccentricity);
    free(fill->rot_angle);
    free(fill->seed);
    free(fill->volFrac);
    free(fill->shieldDist);
    free(fill->radVar);

}


void readFill(fillParameters *simFill, std::ostream& os)
{
    os << "\n### MicroSim_old::readFill";
    os << "\n- file" << MicroSim::fill_file;

    FILE *fr;
    fr = fopen(MicroSim::fill_file.c_str(), "rt") ;


    long i;
    char tempbuff[200];
    char tmpstr1[200], tmpstr2[200];

    char **tmp;
    char *str1, *token;
    char *saveptr1;

    simFill->countFill = 0;

    while (fgets(tempbuff, 200, fr))
    {
        sscanf(tempbuff, "%100s = %100[^;];", tmpstr1, tmpstr2);
        if (tmpstr1[0] != '#')
        {
            if ((strcmp(tmpstr1, "FILLCYLINDER") == 0) || (strcmp(tmpstr1, "FILLSPHERE") == 0) || (strcmp(tmpstr1, "FILLCUBE") == 0) || (strcmp(tmpstr1, "FILLCYLINDERRANDOM") == 0) || (strcmp(tmpstr1, "FILLSPHERERANDOM") == 0))
            {
                simFill->countFill++;
            }
        }
    }

    fclose(fr);

    simFill->fillType     = (fill*)malloc(sizeof(fill)*simFill->countFill);
    simFill->xC           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->yC           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->zC           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->xS           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->xE           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->yS           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->yE           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->zS           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->zE           = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->radius       = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->phase        = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->major_axis   = (double*)malloc(sizeof(double)*simFill->countFill);
    simFill->eccentricity = (double*)malloc(sizeof(double)*simFill->countFill);
    simFill->rot_angle    = (double*)malloc(sizeof(double)*simFill->countFill);
    simFill->seed         = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->volFrac      = (double*)malloc(sizeof(double)*simFill->countFill);
    simFill->shieldDist   = (long*)malloc(sizeof(long)*simFill->countFill);
    simFill->radVar       = (double*)malloc(sizeof(double)*simFill->countFill);

    long j = 0;

    fr = fopen(MicroSim::fill_file.c_str(), "rt");

    while (fgets(tempbuff, 200, fr))
    {
        sscanf(tempbuff, "%100s = %100[^;];", tmpstr1, tmpstr2);

        if ((tmpstr1[0] != '#') || (tmpstr1[0] != '-') || (tmpstr1[0] != '$'))
        {
            if (j >= simFill->countFill)
                break;
            if (strcmp(tmpstr1, "FILLCYLINDER") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*6);
                for (i = 0; i < 6; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j] = FILLCYLINDER;
                simFill->phase[j]    = atol(tmp[0]);
                simFill->xC[j]       = atol(tmp[1]);
                simFill->yC[j]       = atol(tmp[2]);
                simFill->zS[j]       = atol(tmp[3]);
                simFill->zE[j]       = atol(tmp[4]);
                simFill->radius[j]   = atol(tmp[5]);

                //printf("- - Read cylinder parameters - (%d, %d, %d, %d, %d, %d)\n", simFill->phase[j], simFill->xC[j], simFill->yC[j], simFill->zS[j], simFill->zE[j], simFill->radius[j]);
                os << "\n- Reading cylinder parameters - (" << simFill->phase[j] << ", " << simFill->xC[j] << ", " << simFill->yC[j] << ", " << simFill->zS[j] << ", " << simFill->zE[j] << ", " << simFill->radius[j] << ")\n";

                j++;

                for (i = 0; i < 6; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else if (strcmp(tmpstr1, "FILLSPHERE") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*5);
                for (i = 0; i < 5; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j] = FILLSPHERE;
                simFill->phase[j]    = atol(tmp[0]);
                simFill->xC[j]       = atol(tmp[1]);
                simFill->yC[j]       = atol(tmp[2]);
                simFill->zC[j]       = atol(tmp[3]);
                simFill->radius[j]   = atol(tmp[4]);

                j++;

                os << "\n- Read sphere parameters\n";

                for (i = 0; i < 5; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else if (strcmp(tmpstr1, "FILLCUBE") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*7);
                for (i = 0; i < 7; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j] = FILLCUBE;
                simFill->phase[j]    = atol(tmp[0]);
                simFill->xS[j]       = atol(tmp[1]);
                simFill->yS[j]       = atol(tmp[2]);
                simFill->zS[j]       = atol(tmp[3]);
                simFill->xE[j]       = atol(tmp[4]);
                simFill->yE[j]       = atol(tmp[5]);
                simFill->zE[j]       = atol(tmp[6]);

                j++;

                os << "\n- Read cube parameters\n";

                for (i = 0; i < 7; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else if (strcmp(tmpstr1, "FILLELLIPSE") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*8);
                for (i = 0; i < 8; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j]     = FILLELLIPSE;
                simFill->phase[j]        = atol(tmp[0]);
                simFill->xC[j]           = atol(tmp[1]);
                simFill->yC[j]           = atol(tmp[2]);
                simFill->zC[j]           = atol(tmp[3]);
                simFill->major_axis[j]   = atol(tmp[5]);
                simFill->eccentricity[j] = atol(tmp[6]);
                simFill->rot_angle[j]    = atol(tmp[7]);

                j++;

                os << "\n- Read ellipse parameters\n" ;

                for (i = 0; i < 8; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else if (strcmp(tmpstr1, "FILLCYLINDERRANDOM") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*6);
                for (i = 0; i < 6; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j]   = FILLCYLINDERRANDOM;
                simFill->phase[j]      = atol(tmp[0]);
                simFill->radius[j]     = atol(tmp[1]);
                simFill->volFrac[j]    = atof(tmp[2]);
                simFill->shieldDist[j] = atol(tmp[3]);
                simFill->radVar[j]     = atof(tmp[4]);

                j++;

                os << "\n- Read random cylinder filling parameters\n";

                for (i = 0; i < 6; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else if (strcmp(tmpstr1, "FILLSPHERERANDOM") == 0)
            {
                tmp = (char**)malloc(sizeof(char*)*6);
                for (i = 0; i < 6; i++)
                    tmp[i] = (char*)malloc(sizeof(char)*10);

                for (i = 0, str1 = tmpstr2; ; i++, str1 = NULL)
                {
                    token = strtok_r(str1, "{,}", &saveptr1);
                    if (token == NULL)
                        break;
                    strcpy(tmp[i],token);
                }

                simFill->fillType[j]   = FILLSPHERERANDOM;
                simFill->phase[j]      = atol(tmp[0]);
                simFill->radius[j]     = atol(tmp[1]);
                simFill->volFrac[j]    = atof(tmp[2]);
                simFill->shieldDist[j] = atol(tmp[3]);
                simFill->radVar[j]     = atof(tmp[4]);

                j++;

                os << "\n- Reading random sphere filling parameters\n" ;

                for (i = 0; i < 6; i++)
                    free(tmp[i]);
                free(tmp);
            }

            else
                continue;
        }
    }

    fclose(fr);
}


}// end of namespace