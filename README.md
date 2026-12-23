# MARADO: Maxwell-coupled Real-time Atomistic Dynamics and Optics

MARADO propagates macroscopic Maxwell's equations using the Finite-Difference Time-Domain (FDTD) method, coupled to the evolution of quantum-mechanical systems embedded in the simulation grid under the local dipole approximation. This implementation is based on the work of Maxim Sukharev:

* Sukharev, Maxim, and Abraham Nitzan, "Numerical studies of the interaction of an atomic sample with the electromagnetic field in two dimensions". _Phys. Rev. A._, 84(4), 043802 (2011).
* Sukharev, Maxim, "Efficient parallel strategy for molecular plasmonics–A numerical tool for integrating Maxwell-Schrödinger equations in three dimensions". _J. Comput. Phys._, 477, 111920 (2023).
* Sukharev, Maxim, Joseph Subotnik, and Abraham Nitzan, "Dissociation slowdown by collective optical response under strong coupling conditions". _J. Chem. Phys._, 158(8), 084104 (2023).
* Sukharev, Maxim, Joseph E. Subotnik, and Abraham Nitzan, "Unveiling the dance of molecules: Rovibrational dynamics of molecules under intense illumination at complex plasmonic interfaces". _JCTC_, 21(5), 2165-2178 (2025).

The code is designed to let you implement quantum models from scratch, or to interface with external open-source libraries for representing the quantum subsystems.
Currently, the only supported external backend is the open-source code [DFTB+](https://github.com/dftbplus/dftbplus).
The code also contains a TB (Tight-Binding) implementation for simulating quantum subsystems without relying on external libraries.

The current implementation can run on a single node (with optional OpenMP parallelism) and also has the option to run in parallel using MPI.

An inverse design code is included for optimizing the electromagnetic response to a classical source. However, this implementation is still in its early stages and may require further development for full functionality. No documentation is currently provided for this feature.

## Requirements

- [DFTB+](https://github.com/dftbplus/dftbplus) with its library and Fortran API enabled (for FDTD)
- BLAS and LAPACK
- GCC / GNU Fortran (gfortran) >= 13.2.0
- CMake and a C compiler (to build DFTB+)

Optional:
- Open MPI >= 4.1.0 (for MPI parallel runs)
- Python with NumPy and Matplotlib (for the input-creation and data-processing tools)

## Compilation

The FDTD executable links against [DFTB+](https://github.com/dftbplus/dftbplus). Build and install DFTB+ first, using a Fortran compiler compatible with the one used for MARADO.

For the standard build, run the following in the DFTB+ source directory:

```bash
FC=gfortran CC=gcc cmake -S . -B _build \
    -DWITH_API=ON -DINSTANCE_SAFE_BUILD=ON
cmake --build _build --parallel 4
cmake --install _build
```

`WITH_API=ON` installs the library and Fortran module files. `INSTANCE_SAFE_BUILD=ON` supports multiple concurrent DFTB+ instances in one process.

Once installed, set `DFTB_INSTALL_DIR` to the installation prefix and `DFTB_LIB_DIR` to its library directory. With DFTB+'s default installation prefix, from its source directory:

```bash
export DFTB_INSTALL_DIR="$(pwd)/_build/_install"
export DFTB_LIB_DIR="$DFTB_INSTALL_DIR/lib"  # use lib64 if applicable
```

From the MARADO repository directory, build with:

```bash
make
```

For an MPI-enabled build:

```bash
make mpi
```

These commands build both FDTD and the frequency-domain inverse-design program. Their default executable paths are `build/bin/MARADO.e` and `build/bin/MARADO_inv_design.e`.

### DFTB+ with external dispersion support

For a DFTB+ build using the external s-dftd3 library, enable it when building DFTB+. For example, from the DFTB+ source directory:

```bash
FC=gfortran CC=gcc cmake -S . -B _build \
    -DWITH_API=ON -DINSTANCE_SAFE_BUILD=ON -DWITH_SDFTD3=ON \
    -DBUILD_SHARED_LIBS=OFF
cmake --build _build --parallel 4
cmake --install _build
```

In current DFTB+ versions, `WITH_SDFTD3=ON` enables the external library used by the `DftD3` dispersion model. Its dependencies must be available to DFTB+'s build; CMake may find, build, or download them. See the [DFTB+ build instructions](https://github.com/dftbplus/dftbplus/blob/main/INSTALL.rst) for details.

After setting `DFTB_INSTALL_DIR` and `DFTB_LIB_DIR` as above, build MARADO from its repository directory with:

```bash
make DFTB_EXT=1
```

For MPI, use `make mpi DFTB_EXT=1`. This option links the additional s-dftd3, mctc-lib, mstore and toml-f libraries; it does not enable them in DFTB+ itself. They must be available in `DFTB_LIB_DIR` or another linker search path.

Clean the previous build before switching serial/MPI configurations or DFTB+ libraries. `make clean` removes the build directory.

## Running the code

Run `MARADO.e` from the directory where you want to execute the simulation.
That directory must contain an input file named `inp` as well as other files related to the molecular system, medium, sources and detectors. For more details about the input files, check the `tutorials` directory.

The directory `tools` contains Python functions to create the different input files with a detailed description of the arguments required.
Each file-creation function accepts `output_dir`, an existing directory where the file will be written; it defaults to the current directory (`"./"`).
Use `input_creators.list()` and `basic_data_processors.list()` to see the available functions, and pass `help=True` to a function for details.

DFTB molecule files contain the dynamics and output flags on the first line, followed by the
number of atoms, an XYZ comment line, and the atom list.

## FDTD units

The FDTD solver uses atomic units internally. Unless noted below, FDTD input and output files use:

| Quantity | Units |
| --- | --- |
| Time, time steps, printing intervals | fs |
| Grid, detector, source and quantum-group coordinates | nm |
| Energy, TB Hamiltonian, source carrier energy $\hbar\omega$, Drude plasma and damping energies | eV |
| Electric field and source field amplitude | V/nm |
| Magnetic field $H$ | $e/(\mathrm{fs}\,\mathrm{nm})$ |
| Dipole moment and TB dipole matrices | $e\cdot\mathrm{nm}$ |
| Density | $\mathrm{nm}^{-3}$ |

Here $e$ denotes the elementary charge.

**DFTB-specific exceptions:** molecule input coordinates are in angstroms and initial velocities in angstroms/ps. DFTB XYZ output coordinates are in angstroms, optional velocities are in angstroms/ps, and XYZ time headers are in fs. Additional DFTB+ input options follow DFTB+'s conventions; the MARADO HSD reader does not support unit modifiers.

## Output

The variables `mxll_n_detectors` and `mxll_dt_det_print` in the `inp` file control how many detector outputs will be printed and how often.
These outputs correspond to components of the electric and magnetic fields at a point, along a line, on a surface, or in an entire volume (depending on the simulation dimensionality).

Detector definitions must be provided in a file named `detectors.in`, with exactly `mxll_n_detectors` lines.
Each detector output is written in a directory named `output_detector_XXXXXXX` (7-digit numbering), where the directory number matches the corresponding line number in `detectors.in`.

Line detectors write one `<field>_line_<axis>.dat` file per detector. The header lists the spatial coordinates in nm, and each subsequent row contains the time in fs followed by the field values at those coordinates. In 1D, `line_z` uses the first grid coordinate as the z axis.

The variable `mxll_dt_q_print` controls how often information about the quantum systems in `q_groups` is printed.
When omitted, it defaults to the actual quantum time step. Otherwise, it must be at least that step and is rounded up to a whole number of quantum steps.
This information is stored in directories named `output_q_group_XXXX` (4-digit numbering).
The basic output file `energy_and_dipole.dat` contains time in fs, energy in eV and dipole components in $e\cdot\mathrm{nm}$ for each printed system. TB occupation files contain time in fs and dimensionless populations. Depending on the kind of quantum system, additional printing options may be available.
More detailed information will be provided in the future documentation.

## Regression tests

After building the appropriate serial or MPI executable, run the input cases against their `.ok` reference directories with:

```bash
python tests/run_tests.py serial
python tests/run_tests.py mpi
```

Choose one command and enter the requested number of OpenMP threads. The runner copies each case's `inp_serial` or `inp_mpi` to `inp` in its temporary directory. The MPI mode uses 2 processes per active dimension. Numerical values are compared with `RTOL` and `ATOL` defined in the script; the absolute tolerance applies near zero. The temporary directory is removed together with its generated outputs and DFTB+ files. Existing case inputs, reference outputs and other pre-existing files are not changed. The runner exits nonzero if a case fails.

## Publications

1. [Bustamante, Carlos M., Franco P. Bonafé, Maxim Sukharev, Michael Ruggenthaler, Abraham Nitzan, and Angel Rubio, "Molecular polariton dynamics in realistic cavities". _JCTC_ 21(19), 9823-9831 (2025).](https://pubs.acs.org/doi/full/10.1021/acs.jctc.5c01318)
2. [Sidler, Dominik, Carlos M. Bustamante, Franco P. Bonafé, Michael Ruggenthaler, Maxim Sukharev, and Angel Rubio, "Density-functional tight binding meets Maxwell: unraveling the mysteries of (strong) light–matter coupling efficiently". _Nanophotonics_, 14(27), 4941-4955 (2025).](https://www.degruyterbrill.com/document/doi/10.1515/nanoph-2025-0453/html)
3. [Bustamante, Carlos M., Franco P. Bonafé, Richard Richardson, Michael Ruggenthaler, Wenxiang Ying, Abraham Nitzan, Maxim Sukharev, and Angel Rubio, "Collective Rabi-driven vibrational activation in molecular polaritons". _Nano Letters_, 26(15), 5298-5306 (2026).](https://pubs.acs.org/doi/full/10.1021/acs.nanolett.6c00832)
