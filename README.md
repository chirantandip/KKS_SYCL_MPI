# KKS_SYCL_MPI

A multiphase, multicomponent **phase-field solver for microstructure evolution in alloys**, based on the Kim-Kim-Suzuki (KKS) model and written in C++17.

The physics kernels are written once and compiled for any of three backends: **SYCL**, **MPI**, or **MPI + SYCL**. The solver extends [MicroSim](https://github.com/ICME-India/MicroSim), reads MicroSim-style input files, and includes Al-Zn dendritic and eutectic solidification examples.

Developed by Chirantandip Mahanta for the Interdisciplinary Dual Degree Project *Accelerated Phase Field Simulation of Microstructure Evolution* at IIT Madras, guided by Prof. G. Phanikumar.

## Contents

- [Features](#features)
- [The model](#the-model)
- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Running simulations](#running-simulations)
- [Input files](#input-files)
- [Output](#output)
- [How the code works](#how-the-code-works)
- [Performance](#performance)
- [Limitations and known issues](#limitations-and-known-issues)
- [Credits and license](#credits-and-license)
- [References](#references)

## Features

- 2D and 3D simulations with up to 3 phases and 3 components
- One set of kernels for the SYCL, MPI and MPI + SYCL builds
- CPU or GPU execution, with shared or device memory, through SYCL
- Free energies built from tabulated thermodynamic data (CSV)
- Cubic interface anisotropy with crystal rotation
- Optional anti-trapping current
- VTK output that opens in ParaView, and restart from a saved VTK file

## The model

Each phase $p$ has a phase field $\phi_p$, which is 1 inside the phase and 0 outside it. The interface is treated as a mixture of phases that share the same chemical potential.

**Phase evolution** (Allen-Cahn type):

$$
\frac{\partial \phi_p}{\partial t} = -\frac{L}{N} \sum_{q \neq p}^{N} \left[ \frac{\delta F}{\delta \phi_p} - \frac{\delta F}{\delta \phi_q} \right]
$$

**Composition evolution:**

$$
\frac{\partial c_i}{\partial t} = \nabla \cdot \sum_{j=1}^{k-1} M_{ij}(\phi) \nabla \mu_j
$$

**Local constraints**, for mass conservation and equal chemical potential:

$$
c_j = \sum_{p=1}^{N} h(\phi_p)\, c_j^p
\qquad
\frac{\partial f^p}{\partial c_j^p} = \frac{\partial f^q}{\partial c_j^q}
$$

Here $N$ is the number of phases, $k$ the number of components, $L$ the relaxation coefficient, $F$ the total free energy, $f^p$ the free energy of phase $p$, $M$ the mobility and $h$ an interpolation function.

The equations are solved with finite differences in space and explicit Euler steps in time.

## Repository layout

```
KKS_SYCL_MPI/
├── Makefile                   # build, run and clean
├── app/
│   ├── microsim_kks.cpp       # main program
│   ├── microsim_kks.hpp       # collects all sources and selects the backend
│   ├── include/               # headers
│   ├── src/
│   │   ├── founder.gpp.cpp    # command line options and error handling
│   │   ├── io.gpp.cpp         # file reading and writing
│   │   ├── microsim.gpp.cpp   # input parameter classes
│   │   ├── thermo.gsl.cpp     # free energy coefficients from CSV data
│   │   ├── hpc_comm.cpp       # functions shared by all backends
│   │   └── hpc_dynamic.*.cpp  # one file per backend
│   └── shared/
│       ├── htp_cuda/          # functions and kernels adapted from MicroSim
│       └── old2new/           # connects the new code to MicroSim structures
└── sys/
    ├── AlZn-den/              # Al-Zn dendrite
    └── AlZn-eu/               # Al-Zn eutectic
```

## Requirements

- Linux with GNU Make
- [GNU Scientific Library (GSL)](https://www.gnu.org/software/gsl/)
- A compiler for the backend you want:

| Backend | Compiler | Provided by |
|---|---|---|
| `sycl` | `icpx` | Intel oneAPI, including oneDPL |
| `mpi` | `mpicxx` | an MPI library such as Open MPI |
| `mpisycl` | `mpiicpx` | Intel oneAPI, including oneDPL and Intel MPI |

On Ubuntu or Debian, GSL and Open MPI can be installed with:

```bash
sudo apt install build-essential libgsl-dev libopenmpi-dev openmpi-bin
```

For the SYCL backends, load the oneAPI environment first. The default location is:

```bash
source /opt/intel/oneapi/setvars.sh
```

## Quick start

This builds the SYCL version and runs the 2D Al-Zn dendrite on the CPU:

```bash
git clone https://github.com/chirantandip/KKS_SYCL_MPI.git
cd KKS_SYCL_MPI

make build with=sycl
mkdir -p DATA/AlZn-den_2D
make run with=sycl SYS=AlZn-den ID=2D
```

The results are written to `DATA/AlZn-den_2D/`.

> Create the output folder before each new case, as above. The program does not create missing parent folders.

## Running simulations

### With make

```bash
make build with=<backend>
make run   with=<backend> SYS=<system> ID=<case> NP=<processes>
```

| Option | Meaning | Values | Default |
|---|---|---|---|
| `with` | backend | `sycl`, `mpi`, `mpisycl` | `sycl` |
| `SYS` | folder in `sys/` | `AlZn-den`, `AlZn-eu` | `AlZn-den` |
| `ID` | case to run | `2D`, `3D`, and `TEST` for `AlZn-den` | `2D` |
| `NP` | number of MPI processes | 2 or more | `1` |

`make run` reads `sys/<SYS>/Inp<ID>.in` and `sys/<SYS>/Fill<ID>.in`, and writes to `DATA/<SYS>_<ID>/`.

For example, the eutectic with MPI on 4 processes:

```bash
make build with=mpi
mkdir -p DATA/AlZn-eu_2D
make run with=mpi SYS=AlZn-eu ID=2D NP=4
```

Read the [known issues](#limitations-and-known-issues) before relying on MPI results.

- `make clean` **deletes all results in `DATA/`**. It does not remove the executables.
- Every `make` command sets the backend `#include` in `app/microsim_kks.hpp` to match `with`, so git may show that file as modified.

### Without make

```bash
./microsim_kks.sycl -i sys/AlZn-den/Inp2D.in -f sys/AlZn-den/Fill2D.in \
                    -t sys/AlZn-den/tdbs_encrypted -o DATA/my_run -n out --gpu
```

| Option | Meaning | Default |
|---|---|---|
| `-i`, `--infile` | input file | `./Infile.in` |
| `-f`, `--fillfile` | filling file | same as the input file |
| `-t`, `--tdbdir` | folder with the thermodynamic CSV files | `tdbs_encrypted` |
| `-o`, `--outdir` | output folder | `DATA` |
| `-n`, `--name` | prefix of the output files | `data` |
| `-s`, `--shared` | use shared memory instead of device memory (SYCL only) | off |
| `-g`, `--gpu` | run on a GPU (SYCL only) | off, uses the CPU |

### Restarting

To continue from step `n`, set `STARTTIME = n;` in the input file and use the same output folder, name and number of processes. The solver loads `<outdir>/<name>_<n>.vtk`, skips the smoothing stage and runs `NTIMESTEPS` more steps.

## Input files

Each case needs an input file, a filling file and a folder of thermodynamic data. Entries look like `KEY = value;` or `KEY = {a, b, c};`. The semicolon is required, and lines starting with `#` are comments.

Phases and components are numbered from 0 in the order they are listed. **The last phase is the matrix** that fills the rest of the domain, which is the liquid in the examples. Compositions are given for every component except the last.

### Input file

**Domain and time**

| Key | Meaning |
|---|---|
| `DIMENSION` | 2 or 3 |
| `MESH_X`, `MESH_Y`, `MESH_Z` | number of grid cells (`MESH_Z = 1` in 2D) |
| `DELTA_X`, `DELTA_Y`, `DELTA_Z` | grid spacing (m) |
| `DELTA_t` | time step (s) |
| `NTIMESTEPS` | number of time steps |
| `NSMOOTH` | smoothing steps applied to the initial shape |
| `SAVET` | steps between saved files, at least 1 |
| `TRACK_PROGRESS` | steps between timing messages, at least 1 |
| `STARTTIME` | step to restart from, 0 for a new run |

**Phases and material**

| Key | Meaning |
|---|---|
| `NUMPHASES`, `NUMCOMPONENTS` | number of phases and components |
| `PHASES`, `COMPONENTS` | their names, used in the output |
| `tdb_phases` | phase names used in the CSV file names, in the same order as `PHASES` |
| `GAMMA` | interface energy for each pair of phases: 01, 02, 12, ... |
| `Gamma_abc` | third-phase term, used with 3 phases |
| `epsilon` | interface width parameter |
| `V` | molar volume |
| `DIFFUSIVITY` | `{1, phase, D}` for a diagonal matrix, one line per phase |

**Temperature and composition**

| Key | Meaning |
|---|---|
| `T` | simulation temperature (K) |
| `Equilibrium_temperature` | equilibrium temperature (K) |
| `ceq` | `{phase, phase, c}`: equilibrium composition of a phase; `{phase, last phase, c}`: composition of the matrix in equilibrium with it |
| `cfill` | `{last phase, last phase, c}`: initial composition of the matrix. The other phases start at their `ceq` value |
| `c_guess` | initial guess for the phase compositions, in the same format as `ceq` |

**Model options**

| Key | Meaning |
|---|---|
| `ANTITRAPPING` | 1 to include the anti-trapping current (default), 0 to leave it out |
| `Function_anisotropy` | 0 for isotropic, 1 for cubic anisotropy |
| `dab` | anisotropy strength for each pair of phases |
| `Rotation_matrix` | `{phase, phase, angle_x, angle_y, angle_z}`: crystal rotation in degrees |
| `BOUNDARY` | `{field, X+, X-, Y+, Y-, Z+, Z-}` for the fields `phi` and `c`: 1 for no-flux, 3 for periodic |

Use the same boundary type on opposite sides.

Some MicroSim keys in the example files currently have no effect. These include `Tau` (calculated by the solver instead), `Anisotropy_type`, `Noise_phasefield`, `Amp_Noise_Phase`, `Tempgrady`, `Shift`, `BOUNDARY_VALUE`, `WRITEFORMAT`, `WRITEHDF5` and the elasticity settings.

### Filling file

This sets the initial shape of each phase, in grid cells:

| Shape | Format |
|---|---|
| Sphere, or a circle in 2D with `z = 0` | `FILLSPHERE = {phase, x, y, z, radius};` |
| Cylinder along Z | `FILLCYLINDER = {phase, x, y, z_start, z_end, radius};` |
| Box | `FILLCUBE = {phase, x_start, y_start, z_start, x_end, y_end, z_end};` |
| Random spheres | `FILLSPHERERANDOM = {phase, radius, volume_fraction, shield_distance, radius_variation};` |
| Random cylinders | `FILLCYLINDERRANDOM = {phase, radius, volume_fraction, shield_distance, radius_variation};` |

Shapes are applied from top to bottom. Do not leave blank lines in this file, because a blank line makes the solver read the previous shape again.

### Thermodynamic data

The folder holds CSV files with a header line and the temperature in the first column:

| File | Contents | Needed for |
|---|---|---|
| `Composition_<phase>.csv` | equilibrium compositions of the phase and of the matrix | every phase except the last |
| `HSN_<phase>.csv` | second derivatives of the free energy | every phase |

All files for a case must have the same number of rows and the same temperatures, and the range must include `T`. The solver interpolates these tables to build the free energy of each phase.

### Included examples

| Case | Phases | Grid | Description |
|---|---|---|---|
| `AlZn-den` `2D` | FCC_A1, liquid | 400 x 400 | dendrite growing from one seed at 857 K |
| `AlZn-den` `3D` | FCC_A1, liquid | 500 x 500 x 500 | 3D dendrite at 866 K, needs a lot of memory |
| `AlZn-den` `TEST` | FCC_A1, liquid | 120 x 120 | small grid with periodic X boundaries |
| `AlZn-eu` `2D` | FCC_A1, HCP_A3, liquid | 400 x 100 | lamellar eutectic at 650 K |
| `AlZn-eu` `3D` | FCC_A1, HCP_A3, liquid | 100 x 100 x 100 | 3D eutectic at 653 K |

## Output

With `make run`, the output name is `out`:

| File | Contents |
|---|---|
| `out_<step>.vtk` | phase fields and compositions at a saved step |
| `out.log` | parameters read and progress of the run |
| `out.structs.md` | parameters passed to the kernels |
| `out.time.csv` | elapsed time in seconds against step |

With several MPI processes, each one writes its own part of the domain to `Processor_<rank>/`.

The `.vtk` files open directly in [ParaView](https://www.paraview.org/). The axes are stored in reverse order, so the solver's X axis appears as Z in ParaView, and 2D results lie in the YZ plane.

## How the code works

**Kernels** are C++ classes with an `operator()` that updates one grid cell. They contain no SYCL or MPI calls, so the same class works with every backend.

**Backend functions** in the `hpc::` namespace hide the differences between frameworks. Each backend provides its own version of functions such as `hpc::enqueue`, `hpc::mallocate`, `hpc::copy`, `hpc::wait` and `hpc::send_recv_ghost_rows`. For example, `hpc::enqueue` is a `parallel_for` in SYCL and a nested loop in the MPI build.

Each time step does the following:

1. Save the fields, if a save is due.
2. Exchange boundary layers between MPI processes and apply the boundary conditions.
3. `calcPhaseComp`: find the composition of each phase.
4. `computeDrivingForce`: calculate the driving force for the transformation.
5. `updatePhi`: update the phase fields.
6. `updateComposition`: update the compositions.

With MPI, the domain is split along the X axis.

| Namespace | Contents |
|---|---|
| `hpc::` | backend functions |
| `io::` | file reading and writing |
| `MicroSim::` | input parameters and simulation settings |
| `MicroSim_old::` | code adapted from MicroSim |

**To add a backend**, write `app/src/hpc_dynamic.<name>.cpp` with the functions declared in `app/include/hpc.comm.hpp`, then add a matching `with=<name>` block to the `Makefile`.

**To allow more phases or components**, raise the `MICROSIM_MAX_NUM_*` values at the top of `app/microsim_kks.hpp` and rebuild.

## Performance

The project report compared the three builds on the Al-Zn dendrite, using a 1024 x 1024 grid for 500 steps on a 32-vCPU Intel Xeon (Ice Lake) AWS instance:

- SYCL was faster than MPI for every number of processes tested.
- MPI + SYCL performed similarly to SYCL alone; adding MPI processes did not speed it up.
- MPI alone showed good speedup as processes were added.

In separate tests on Intel DevCloud, the SYCL solver ran faster than MicroSim's OpenCL solver, shared memory was faster than device memory, and GPUs gave the best performance.

## Limitations and known issues

- **MPI with 1 process fails.** An MPI build run with `NP=1`, which is the default, stops with an "invalid rank" error. Use the `sycl` build for single-process runs.
- **MPI results depend on the number of processes.** In a short 2D test, a 2-process run differed from a 1-process run near the edge between the two subdomains. In the current code, every process applies the X boundary conditions at its own edges, including the internal ones. Treat multi-process results as experimental, and do not use periodic X boundaries with more than one process.
- Only no-flux and periodic boundary conditions are implemented.
- Simulations are isothermal.
- Output is ASCII VTK only.

## Credits and license

The code in `app/shared/htp_cuda/` is modified from the CUDA KKS solver in [MicroSim](https://github.com/ICME-India/MicroSim), which is licensed under the [GNU General Public License v3.0](https://www.gnu.org/licenses/gpl-3.0.html). This project is distributed under the same license.

## References

1. S. G. Kim, W. T. Kim and T. Suzuki, "Phase-field model for binary alloys", *Physical Review E* 60, 7186 (1999). [doi:10.1103/PhysRevE.60.7186](https://doi.org/10.1103/PhysRevE.60.7186)
2. J. Eiken, B. Böttger and I. Steinbach, "Multiphase-field approach for multicomponent alloys with extrapolation scheme for numerical application", *Physical Review E* 73, 066122 (2006). [doi:10.1103/PhysRevE.73.066122](https://doi.org/10.1103/PhysRevE.73.066122)
3. S. G. Kim, "A phase-field model with antitrapping current for multicomponent alloys with arbitrary thermodynamic properties", *Acta Materialia* 55, 4391 (2007). [doi:10.1016/j.actamat.2007.04.004](https://doi.org/10.1016/j.actamat.2007.04.004)
