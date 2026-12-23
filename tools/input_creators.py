import builtins
from os import PathLike
from pathlib import Path
from typing import Union

import numpy as np


def list(help=False):
    """Print the available input-creation functions.

    help: print this description instead of the function list.
    Pass help=True to a creator for its arguments.
    """
    if help:
        print(list.__doc__)
        return
    print(
        "list, inp_file, detectors_file, medium_file, mol_group_file\n"
        "tb_molecule_file, dftb_molecule_file, sources_file\n"
        "Internal helpers: _hsd_value_to_str, _dftb_params_to_hsd"
    )


def inp_file(mxll_dimensions=None, mxll_boundaries=None, mxll_npml=None,
                    mxll_2D_mode=None, mxll_n_media=None, mxll_n_q_groups=None,
                    mxll_n_detectors=None, mpi_procs_per_axis=None, mxll_box_size=None,
                    mxll_total_time=None, mxll_dr=None, mxll_dt=None,
                    mxll_dt_q=None, mxll_dt_det_print=None, mxll_dt_q_print=None,
                    mxll_density_factor=None, help=False, mxll_freq_euler=None,
                    mxll_eps_r=None, output_dir: Union[str, PathLike] = "."):

    if help:
            print("The following parameters can be set in the 'inp' file for the Mxll simulation:")
            print("")
            print(
                   "mxll_dimensions       -> Mxll dimensions: 1, 2, 3\n"
                   "mxll_boundaries(3)    -> Mxll boundary conditions: \"close\", \"periodic\", \"cpml\", \"none\"\n"
                   "mxll_npml             -> Mxll PML thickness in number of grid points.\n"
                   "mxll_2D_mode          -> Mxll 2D mode: \"TMz\", \"TEz\", \"full\", \"none\"\n"
                   "mxll_n_media          -> Number of media to check in the \"medium_xxxx.in\" file.\n"
                   "mxll_n_q_groups       -> Number of quantum groups to check in the \"mol_group_xxxxxxx.in\" file.\n"
                   "mxll_n_detectors      -> Number of detectors to check in the \"detectors.in\" file.\n"
                   "mpi_procs_per_axis(3) -> Number of MPI processes per axis, when running in parallel.\n"
                   "mxll_box_size(3)      -> Size of each dimension in nm for the Mxll simulation box.\n" 
                   "                         The origin is always moved at the center of the box.\n"
                   "mxll_total_time       -> Total simulation time in fs.\n"
                   "mxll_dr               -> Spatial step in nm.\n"
                   "mxll_dt               -> Maxwell time step in fs. It will be automatically reduced if it is larger \n"
                   "                         than the stability limit for the Maxwell solver (dr/(2*c)).\n"
                   "mxll_dt_q             -> Quantum time step in fs; with quantum groups, it must be at least\n"
                   "                         the Maxwell step. The actual quantum step is rounded to its nearest multiple.\n"
                   "mxll_dt_det_print     -> Detector printing interval in fs; 0 or omitted uses the Maxwell step.\n"
                   "mxll_dt_q_print       -> Quantum printing interval in fs; 0 or omitted uses the actual quantum step.\n"
                   "                         Otherwise it must be at least that step and is rounded up to a whole\n"
                   "                         number of quantum steps.\n"
                   "mxll_density_factor   -> Density factor in units of 1/nm^3.\n"
                   "mxll_eps_r            -> Relative permittivity; currently unused by the simulation.\n"
                   "mxll_freq_euler       -> Frequency of Euler steps for quantum propagation; a value <= 0\n"
                   "                         uses the total number of Maxwell steps plus one. Default: 0.\n"
                   "output_dir            -> Existing directory where the input file is created. Default: \".\".\n")
            return

    for name, value in (("mxll_boundaries", mxll_boundaries),
                        ("mpi_procs_per_axis", mpi_procs_per_axis),
                        ("mxll_box_size", mxll_box_size)):
        if value is not None and (not isinstance(value, (builtins.list, tuple, np.ndarray))
                                  or np.ndim(value) != 1 or len(value) not in (1, 2, 3)):
            print(f"Error: {name} must be a sequence with 1, 2 or 3 elements.")
            return

    inp_file = open(Path(output_dir) / "inp", "w")

    inp_file.write("&MARADO\n")

    if mxll_dimensions is not None:
        inp_file.write("mxll_dimensions = "+str(int(mxll_dimensions))+"\n")

    if mxll_boundaries is not None:
        if len(mxll_boundaries) == 1:
            inp_file.write("mxll_boundaries = \""+ mxll_boundaries[0] + "\"\n")
        elif len(mxll_boundaries) == 2:
            inp_file.write("mxll_boundaries = \""+ mxll_boundaries[0] + "\", \"" + mxll_boundaries[1] + "\"\n")
        elif len(mxll_boundaries) == 3:
            inp_file.write("mxll_boundaries = \""+ mxll_boundaries[0] + "\", \"" + mxll_boundaries[1] + "\", \"" + mxll_boundaries[2] + "\"\n")

    if mxll_npml is not None:
        inp_file.write("mxll_npml = "+str(int(mxll_npml))+"\n")

    if mxll_2D_mode is not None:
        inp_file.write("mxll_2D_mode = \""+ mxll_2D_mode + "\" \n")

    if mxll_n_media is not None:
        inp_file.write("mxll_n_media = "+str(int(mxll_n_media))+"\n")

    if mxll_n_q_groups is not None:
        inp_file.write("mxll_n_q_groups = "+str(int(mxll_n_q_groups))+"\n")

    if mxll_n_detectors is not None:
        inp_file.write("mxll_n_detectors = "+str(int(mxll_n_detectors))+"\n")

    if mpi_procs_per_axis is not None:
        inp_file.write("mpi_procs_per_axis = " + ", ".join(str(int(value)) for value in mpi_procs_per_axis) + "\n")

    if mxll_box_size is not None:
        if len(mxll_box_size) == 1:
            inp_file.write("mxll_box_size = "+str(float(mxll_box_size[0]))+"\n")
        elif len(mxll_box_size) == 2:
            inp_file.write("mxll_box_size = "+str(float(mxll_box_size[0]))+", "+str(float(mxll_box_size[1]))+"\n")
        elif len(mxll_box_size) == 3:
            inp_file.write("mxll_box_size = "+str(float(mxll_box_size[0]))+", "+str(float(mxll_box_size[1]))+", "+str(float(mxll_box_size[2]))+"\n")

    if mxll_total_time is not None:
        inp_file.write("mxll_total_time = "+str(float(mxll_total_time))+"\n")

    if mxll_dr is not None:
        inp_file.write("mxll_dr = "+str(float(mxll_dr))+"\n")

    if mxll_dt is not None:
        inp_file.write("mxll_dt = "+str(float(mxll_dt))+"\n")

    if mxll_dt_q is not None:
        inp_file.write("mxll_dt_q = "+str(float(mxll_dt_q))+"\n")

    if mxll_dt_det_print is not None:
        inp_file.write("mxll_dt_det_print = "+str(float(mxll_dt_det_print))+"\n")

    if mxll_dt_q_print is not None:
        inp_file.write("mxll_dt_q_print = "+str(float(mxll_dt_q_print))+"\n")

    if mxll_density_factor is not None:
        inp_file.write("mxll_density_factor = "+str(float(mxll_density_factor))+"\n")

    if mxll_eps_r is not None:
        inp_file.write("mxll_eps_r = "+str(float(mxll_eps_r))+"\n")

    if mxll_freq_euler is not None:
        inp_file.write("mxll_freq_euler = "+str(int(mxll_freq_euler))+"\n")

    inp_file.write("/\n")

    inp_file.close()

    return

########################################################################################################################################################################################################################

def detectors_file(detector_type=None, detected_field=None, 
                        x_min=0.0, x_max=0.0, 
                        y_min=0.0, y_max=0.0, 
                        z_min=0.0, z_max=0.0,
                        file_exist=False, help=False, output_dir: Union[str, PathLike] = "."):
    
    if help:
        print("The following parameters can be set in the 'detectors.in' file for the Mxll simulation:")
        print("")
        print(
            "detector_type   -> Type of detector: \"point\", \"line_x\", \"line_y\", \"line_z\",\n"
            "                                     \"plane_xy\", \"plane_yz\", \"plane_zx\", \"volume\".\n"
            "detected_field  -> Detected field: \"Ex\", \"Ey\", \"Ez\", \"Hx\", \"Hy\", \"Hz\".\n"
            "                   Electric fields are printed in V/nm and magnetic fields in e/(fs*nm).\n"
            "x_min, x_max    -> Minimum and maximum x coordinates of the detector in nm.\n"
            "y_min, y_max    -> Minimum and maximum y coordinates of the detector in nm.\n"
            "z_min, z_max    -> Minimum and maximum z coordinates of the detector in nm.\n"
            "                   For a point, use the minimum coordinates. For a line or plane, use\n"
            "                   min/max for varying axes and min for each fixed axis. In 1D, point\n"
            "                   uses x_min and line_z uses x_min/x_max.\n"
            "file_exist      -> Whether the detectors.in file already exists. If True, the new detector \n"
            "                   will be added at the end of the file. Default: False.\n"
            "output_dir      -> Existing directory where the input file is created. Default: \".\".\n")
        return        

    if detector_type is None or detected_field is None:
        print("Error: detector_type and detected_field must be specified.")
        return

    if detector_type.lower() not in ("point", "line_x", "line_y", "line_z", "plane_xy", "plane_yz", "plane_zx", "volume"):
        print("Error: invalid detector_type; use help=True for supported values.")
        return
    if detected_field.lower() not in ("ex", "ey", "ez", "hx", "hy", "hz"):
        print("Error: invalid detected_field; use help=True for supported values.")
        return
    detector_type = detector_type.lower()
    detected_field = detected_field.lower()
    
    if file_exist:
        mode = "a"
    else:
        mode = "w"

    det_file = open(Path(output_dir) / "detectors.in", mode)


    det_file.write("\"" + detector_type + "\"" +"   \""+ detected_field +"\"   "+
                   str(x_min)+" "+str(x_max)+" "+str(y_min)+" "+str(y_max)+" "+str(z_min)+" "+str(z_max)+"\n")

    det_file.close()

    return

########################################################################################################################################################################################################################

def medium_file(file_number=1, medium_type="dielectric", relative_permitivity=1.0,
                      omega=None, gamma=None, material=None, coordinates=None, help=False,
                      output_dir: Union[str, PathLike] = "."):
    
    if help:
        print("The following parameters can be set in the 'medium_xxxx.in' file for the Mxll simulation:")
        print("")
        print(
            "file_number          -> Number of the medium file, starting from 1. It should be consistent with \n"
            "                        the number of media specified in the 'inp' file.\n"
            "medium_type          -> Type of medium: \"dielectric\", \"drude\", \"drude-lorentz\". Default: \"dielectric\".\n"
            "relative_permitivity -> Dimensionless relative permittivity. Default: 1.0.\n"
            "omega                -> Plasma energy hbar*omega in eV for a drude medium.\n"
            "gamma                -> Damping energy hbar*gamma in eV for a drude medium.\n"
            "material             -> Material name for drude-lorentz medium: 'Ag', 'Au' and 'Al' for the moment.\n"
            "coordinates          -> Grid-point coordinates in nm: shape (n_points, dimensions),\n"
            "                        or a single point with 1, 2 or 3 coordinates. For multiple\n"
            "                        1D points use shape (n_points, 1).\n"
            "output_dir           -> Existing directory where the input file is created. Default: \".\".\n")
        return

    if coordinates is None:
        print("Error: coordinates must be specified.")
        return

    if not isinstance(coordinates, (builtins.list, np.ndarray)):
        print("Error: coordinates must be a list or a numpy array.")
        return

    # Accept either a single coordinate vector (e.g. [x, y, z]) or
    # a list/array of coordinate vectors (e.g. [[x1, y1, z1], [x2, y2, z2]]).
    coord_array = np.asarray(coordinates)
    if coord_array.ndim == 0:
        # Single scalar coordinate.
        coord_array = coord_array.reshape(1, 1)
    elif coord_array.ndim == 1:
        # Single point provided.
        coord_array = coord_array.reshape(1, -1)
    elif coord_array.ndim != 2:
        print("Error: coordinates should be a 1D or 2D array-like object.")
        return

    # Accept transposed point arrays such as shape (dim, n_points).
    if coord_array.ndim == 2:
        if coord_array.shape[1] not in (1, 2, 3) and coord_array.shape[0] in (1, 2, 3):
            coord_array = coord_array.T

    n = coord_array.shape[0]
    dimensions = coord_array.shape[1]
    if n == 0 or dimensions < 1 or dimensions > 3:
        print("Error: coordinates should have 1, 2 or 3 elements for the x, y and z coordinates of the medium grid points.")
        return

    if medium_type not in ["dielectric", "drude", "drude-lorentz"]:
        print("Error: medium_type should be one of the following: \"dielectric\", \"drude\", \"drude-lorentz\".")
        return

    if medium_type == "drude" and (omega is None or gamma is None):
        print("Error: omega and gamma must be specified for a drude medium.")
        return
    if medium_type == "drude-lorentz" and material not in ("Ag", "Au", "Al"):
        print("Error: material must be Ag, Au or Al for a drude-lorentz medium.")
        return

    id_number = str(file_number).zfill(4)
    with open(Path(output_dir) / ("medium_" + id_number + ".in"), "w") as medium_file:
        medium_file.write("\"" + medium_type + "\"\n")
        if medium_type == "dielectric":
            medium_file.write(str(float(relative_permitivity)) + "\n")
        elif medium_type == "drude":
            medium_file.write(str(omega) + " " + str(gamma) + "  " + str(relative_permitivity) + "\n")
        else:
            medium_file.write("\"" + material + "\"      " + str(relative_permitivity) + "\n")
        for point in coord_array:
            medium_file.write(" ".join(str(value) for value in point) + "\n")

    print("Your medium occupies " + str(n) + " grid points in " + str(dimensions) + " dimensions.")

    return

########################################################################################################################################################################################################################

def mol_group_file(file_number=1, number_of_q_systems=None, group_type="material", q_system_type="dftb", print_options="print_none",
                         mol_file_list=None, coordinates=None, print_list=None, help=False,
                         output_dir: Union[str, PathLike] = "."):
    
    if help:
        print("The following parameters can be set in the 'mol_group_xxxxxxx.in' file for the Mxll simulation:")
        print("")
        print(
            "file_number         -> Number of the molecule group file, starting from 1. It should be consistent with \n"
            "                       the number of quantum groups specified in the 'inp' file.\n"
            "number_of_q_systems -> Number of quantum systems in the group.\n"
            "group_type          -> Type of quantum group: \"material\" for a quantum group with quantum systems placed one next to the other\n"
            "                       or \"single\" for single quantum systems. Default: \"material\".\n"
            "q_system_type       -> Type of quantum systems: \"dftb\" or \"tb\". Default: \"dftb\".\n"
            "print_options       -> Printing options for the quantum system: \"print_none\", \"print_all\", \"print_selected\". Default: \"print_none\".\n"
            "mol_file_list       -> Molecule file number for each quantum system, in the same order as coordinates.\n"
            "coordinates         -> Positions in nm: one scalar per system in 1D, or an array of shape\n"
            "                       (number_of_q_systems, dimensions), where dimensions is 1, 2 or 3.\n"
            "print_list          -> Zero-based Python indices to print when print_options is \"print_selected\".\n"
            "output_dir          -> Existing directory where the input file is created. Default: \".\".\n"
            "   \n"
            "REMEMBER: You need the \".skf\" files with all the atomic interactions for the atoms in your molecule, in the same directory as your inp file.")

        return    

    if number_of_q_systems is None or mol_file_list is None or coordinates is None:
        print("Error: number_of_q_systems, mol_file_list and coordinates must be specified.")
        return
    
    if print_options == "print_selected" and print_list is None:
        print("Error: print_list must be specified when print_options is \"print_selected\".")
        return

    if group_type not in ("material", "single") or q_system_type not in ("dftb", "tb"):
        print("Error: group_type must be 'material' or 'single', and q_system_type must be 'dftb' or 'tb'.")
        return
    if print_options not in ("print_none", "print_all", "print_selected"):
        print("Error: print_options must be 'print_none', 'print_all' or 'print_selected'.")
        return

    try:
        coord_array = np.asarray(coordinates)
    except ValueError:
        print("Error: coordinates must have the same number of components for every quantum system.")
        return

    if coord_array.ndim == 1:
        coord_array = coord_array.reshape(-1, 1)
    if coord_array.ndim != 2 or coord_array.shape[1] not in (1, 2, 3):
        print("Error: coordinates must have shape (number_of_q_systems, dimensions), with 1 to 3 dimensions.")
        return

    n = len(coord_array)

    if n == 0 or n != number_of_q_systems:
        print("Error: The number of coordinates should be equal to the number of quantum systems.")
        return

    if number_of_q_systems != len(mol_file_list):
        print("Error: The number of elements in mol_file_list should be equal to the number of quantum systems.")
        return

    if print_options == "print_selected" and any(
        not isinstance(i, (int, np.integer)) or i < 0 or i >= n for i in print_list
    ):
        print("Error: print_list must contain zero-based indices of quantum systems in this group.")
        return

    with open(Path(output_dir) / ("mol_group_" + str(file_number).zfill(7) + ".in"), "w") as mol_group_file:
        mol_group_file.write("\"" + group_type + "\"   \"" + q_system_type + "\"   " + str(number_of_q_systems) + "   \"" + print_options + "\"\n")
        for i in range(n):
            line = str(i+1) + "   " + str(mol_file_list[i]) + "   " + " ".join(str(value) for value in coord_array[i])
            if print_options == "print_selected":
                line += "   \"print_on\"" if i in print_list else "   \"print_off\""
            mol_group_file.write(line + "\n")

    return

########################################################################################################################################################################################################################

def tb_molecule_file(file_number=1, n_basis=None, n_particles=None, basis_type=None, print_occupations=False, 
                     external_src_file=None, H0=None, mu_x=None, mu_y=None, mu_z=None, 
                     rho_init=None, help=False, output_dir: Union[str, PathLike] = "."):

    if help:
        print("The following parameters can be set in the 'molecule_xxxxxxx.in' file for the Mxll simulation:")
        print("")
        print(
            "file_number               -> Number of the molecule file, starting from 1. It should be consistent with \n"
            "                             the file list specified in the 'mol_group_xxxxxxx.in' file.\n"
            "n_basis                   -> Number of basis functions.\n"
            "n_particles               -> Required number of particles; used to initialize occupations when rho_init is absent.\n"
            "basis_type                -> Type of basis set used, 'atomic' or 'molecular_orbital'.\n"
            "print_occupations         -> Whether to print occupations at the quantum printing interval. Default: False.\n"
            "external_src_file         -> Path to the external source file, with Ex Ey Ez in V/nm per quantum step.\n"
            "H0(n_basis, n_basis)      -> Initial Hamiltonian matrix in eV.\n"
            "mu_x, mu_y, mu_z(n_basis, n_basis) -> Dipole moment matrix components in e*nm.\n"
            "rho_init(n_basis, n_basis)-> Dimensionless initial density matrix. If omitted, the default has\n"
            "                             n_particles 1's on the diagonal and 0's elsewhere.\n"
            "output_dir                -> Existing directory where the input file is created. Default: \".\".\n"
        )
        return

    if n_basis is None or n_particles is None or basis_type is None or H0 is None or mu_x is None or mu_y is None or mu_z is None:
        print("Error: n_basis, n_particles, basis_type, H0, mu_x, mu_y, and mu_z must all be provided.")
        return

    if basis_type == "atomic":
        basis_type_str = "atomic_basis"
    elif basis_type == "molecular_orbital":
        basis_type_str = "molecular_orbital_basis"
    else:
        print("Error: Invalid basis_type. Must be 'atomic' or 'molecular_orbital'.")
        return

    if not isinstance(n_basis, (int, np.integer)) or n_basis < 1 or \
       not isinstance(n_particles, (int, np.integer)) or not 0 <= n_particles <= n_basis:
        print("Error: n_basis must be positive and n_particles must be an integer between 0 and n_basis.")
        return

    H0, mu_x, mu_y, mu_z = (np.asarray(matrix) for matrix in (H0, mu_x, mu_y, mu_z))
    if rho_init is not None:
        rho_init = np.asarray(rho_init)
    matrices = (H0, mu_x, mu_y, mu_z) + (() if rho_init is None else (rho_init,))
    if any(matrix.shape != (n_basis, n_basis) for matrix in matrices):
        print("Error: all supplied matrices must have shape (n_basis, n_basis).")
        return

    molecule_file = open(Path(output_dir) / ("molecule_" + str(file_number).zfill(7) + ".in"), "w")
    molecule_file.write(str(n_basis) + "   " + str(n_particles) + "\n")
    if print_occupations:
        print_occ_str = "print_occ_on"
    else:
        print_occ_str = "print_occ_off"

    if rho_init is not None:
        rho_in_str = "set_initial_occ_on"
    else:
        rho_in_str = "set_initial_occ_off"

    molecule_file.write(basis_type_str + "   " + print_occ_str + "   " + rho_in_str + "\n")

    if external_src_file is not None:
        external_src_str = "external_src_on"
    else:
        external_src_str = "external_src_off"

    molecule_file.write(external_src_str + "\n")

    if external_src_file is not None:
        molecule_file.write(external_src_file + "\n")

    if rho_init is not None:
        for j in range(n_basis):
            for i in range(n_basis):
                molecule_file.write(str(i+1)+"  "+str(j+1)+"   "+str(H0[i,j])+"   "+
                                    str(mu_x[i,j])+"   "+str(mu_y[i,j])+"   "+
                                    str(mu_z[i,j])+"   "+str(np.real(rho_init[i,j]))+ "     "+
                                    str(np.imag(rho_init[i,j])) + "\n")
    else:
        for j in range(n_basis):
            for i in range(n_basis):
                molecule_file.write(str(i+1)+"  "+str(j+1)+"   "+str(H0[i,j])+"   "+
                                    str(mu_x[i,j])+"   "+str(mu_y[i,j])+"   "+
                                    str(mu_z[i,j]) + "\n")

    molecule_file.close()
    return

########################################################################################################################################################################################################################

def _hsd_value_to_str(value):
    """Converts a Python value to its DFTB+ (HSD) text representation."""

    if isinstance(value, (bool, np.bool_)):
        return "Yes" if value else "No"
    if isinstance(value, str):
        return "\"" + value + "\""
    if isinstance(value, (builtins.list, tuple, np.ndarray)):
        return " ".join(_hsd_value_to_str(v) for v in np.ravel(value))
    return str(value)

def _dftb_params_to_hsd(params, indent=0):
    """Converts a nested dictionary into lines of DFTB+ (HSD) text: dictionaries become 'Name {' blocks
    and any other value becomes 'Name = value'."""

    lines = []
    pad = "    " * indent

    for key, value in params.items():
        if isinstance(value, dict):
            lines.append(pad + str(key) + " {")
            lines.extend(_dftb_params_to_hsd(value, indent + 1))
            lines.append(pad + "}")
        else:
            lines.append(pad + str(key) + " = " + _hsd_value_to_str(value))

    return lines

def dftb_molecule_file(file_number=1, n_atoms=None, n_atom_types=None,
                              dynamics_type=None, print_coordinates=False,
                              print_charges=False, euler_steps=None,
                              atom_types_list=None, max_angular_momentum_list=None, scc_tolerance=None,
                              atoms_list=None, atom_coordinates=None, 
                              initial_velocities=None, external_src_file=None, dftb_params=None,
                              help=False, print_velocities=False, output_dir: Union[str, PathLike] = "."):
    
    if help:
        print("The following parameters can be set in the 'molecule_xxxxxxx.in' file for the Mxll simulation:")
        print("")
        print(
            "file_number               -> Number of the molecule file, starting from 1. It should be consistent with \n"
            "                             the file list specified in the 'mol_group_xxxxxxx.in' file.\n"
            "n_atoms                   -> Number of atoms in the molecule.\n"
            "dynamics_type             -> Type of dynamics: \"electrons\", \"ehrenfest\" or \"born-oppenheimer\".\n"
            "print_coordinates         -> Whether to print the coordinates of the atoms at every time step: True or False. Default: False.\n"
            "print_charges             -> Whether to print the charges of the atoms at every time step: True or False. Default: False.\n"
            "print_velocities          -> Whether to include velocities with coordinates for Born-Oppenheimer dynamics: True or False. Default: False.\n"
            "Euler-step frequency is set globally using mxll_freq_euler in inp_file, not in this file.\n"
            "atoms_list                -> List of atoms in the molecule with dimension (n_atoms).\n"
            "atom_coordinates          -> Array of shape (n_atoms, 3) with the x, y and z coordinates of each atom in Angstroms.\n"
            "initial_velocities        -> Array of shape (n_atoms, 3) with the initial velocities of each atom in Angstroms per picosecond.\n"
            "external_src_file         -> Path to the external source file if an external source is applied.\n"
            "dftb_params               -> Nested dictionary with extra DFTB+ options. A dictionary becomes a DFTB+ block and any\n"
            "                             other value becomes 'Name = value' (True/False -> Yes/No, lists -> space separated).\n"
            "                             Example: {\"Hamiltonian\": {\"DFTB\": {\"SCC\": True,\n"
            "                                       \"MaxAngularMomentum\": {\"N\": \"p\"}}}}\n"
            "output_dir                -> Existing directory where the input file is created. Default: \".\".\n")

        return
    
    if euler_steps is not None:
        print("Error: euler_steps is no longer set in the molecule file; use mxll_freq_euler in inp_file.")
        return

    if n_atom_types is not None or atom_types_list is not None or max_angular_momentum_list is not None \
    or scc_tolerance is not None:
        print("Error: atom-type and SCC options have changed; set MaxAngularMomentum and SCC options in dftb_params.")
        return

    if n_atoms is None or dynamics_type is None or atoms_list is None or atom_coordinates is None:
        print("Error: n_atoms, dynamics_type, atoms_list and atom_coordinates must be specified.")

        return

    if not isinstance(n_atoms, (int, np.integer)) or n_atoms < 1:
        print("Error: n_atoms must be a positive integer.")
        return
    if dynamics_type not in ("electrons", "ehrenfest", "born-oppenheimer"):
        print("Error: dynamics_type must be 'electrons', 'ehrenfest' or 'born-oppenheimer'.")
        return
    if len(atoms_list) != n_atoms or np.shape(atom_coordinates) != (n_atoms, 3):
        print("Error: atoms_list must contain n_atoms names and atom_coordinates must have shape (n_atoms, 3).")
        return
    if initial_velocities is not None and np.shape(initial_velocities) != (n_atoms, 3):
        print("Error: initial_velocities must have shape (n_atoms, 3).")
        return
    if dftb_params is not None and not isinstance(dftb_params, dict):
        print("Error: dftb_params must be a dictionary.")
        return

    molecule_file = open(Path(output_dir) / ("molecule_" + str(file_number).zfill(7) + ".in"), "w")

    if print_coordinates:
        print_coordinates_str = "print_coordinates_on"
    else:        
        print_coordinates_str = "print_coordinates_off"

    if print_charges:
        print_charges_str = "print_charges_on"
    else:
        print_charges_str = "print_charges_off"

    if print_velocities:
        print_velocities_str = "print_velocities_on"
    else:
        print_velocities_str = "print_velocities_off"

    molecule_file.write("\"" + dynamics_type + "\"   \"" + print_coordinates_str + "\"   \"" + print_charges_str +
                        "\"   \"" + print_velocities_str + "\"\n")
    molecule_file.write(str(n_atoms) + "\n\n")

    if (dynamics_type != "electrons" and initial_velocities is None):
        initial_velocities = [[0.0, 0.0, 0.0] for _ in range(n_atoms)]
        

    for i in range(n_atoms):

        if (dynamics_type == "electrons"):
            molecule_file.write("  \"" + atoms_list[i] + "\"   " + str(atom_coordinates[i][0]) + " " +
                                str(atom_coordinates[i][1]) + " " + str(atom_coordinates[i][2]) + "\n")
        else:
            molecule_file.write("  \"" + atoms_list[i] + "\"   " + str(atom_coordinates[i][0]) + " " +
                                str(atom_coordinates[i][1]) + " " + str(atom_coordinates[i][2]) + " " +
                                str(initial_velocities[i][0]) + " " + str(initial_velocities[i][1]) + " " + str(initial_velocities[i][2]) + "\n")


    if external_src_file is not None:
        molecule_file.write(external_src_file + "\n")
    elif dftb_params:
        # The external source line must be empty so the DFTB+ block is not mistaken for a file name.
        molecule_file.write("\n")

    if dftb_params:
        molecule_file.write("\n".join(_dftb_params_to_hsd(dftb_params)) + "\n")

    molecule_file.close()

    return

########################################################################################################################################################################################################################

def sources_file(source_type=None, polarization=None, field_amp=None, frequency=None, t0=None, tau=None, t_init=None, t_end=None, phase=None,
                r0=None, radius=None, phi=None, theta=None, psi=None, x_min=None, x_max=None, y_min=None, y_max=None, z_min=None, z_max=None,
                w0=None, d_src=None, length=None, height=None,
                file_exists=False, help=False, output_dir: Union[str, PathLike] = "."):
    
    if help:
        print("The following parameters can be set in the 'sources.in' file for the Mxll simulation:")
        print("")
        print(
            "source_type  -> Type of source: \"point\", \"plane_wave\", \"gaussbeam\".\n"

            "   Variables for point source \n"
            "       - polarization -> Polarization of the \"point\" source: \"x\", \"y\" or \"z\" \n"
            "       - field_amp    -> Effective electric-field amplitude in V/nm, distributed by the spatial kernel.\n"
            "       - frequency    -> Carrier energy hbar*omega in eV.\n"
            "       - t0           -> Time origin of the source in fs.\n"
            "       - tau          -> Gaussian envelope parameter in fs: exp(-((t-t0)/tau)^2).\n"
            "       - t_init       -> Initial time of the source in fs. The source will be turned on at this time step.\n"
            "       - t_end        -> Final time of the source in fs. The source will be turned off after this time step.\n"
            "       - phase        -> Carrier phase in radians.\n"
            "       - r0(3)        -> Position of the center of the \"point\" source in nm. \n"
            "       - radius       -> Spatial kernel radius in nm (rounded down to grid steps).\n"

            "   Variables for plane wave source \n"
            "       - field_amp    -> Electric-field amplitude in V/nm.\n"
            "       - phi          -> Angle between the x-axis and the projection of the wavevector of the \"plane_wave\" source on the xy-plane in degrees. \n"
            "       - theta        -> Angle between the z-axis and the wavevector of the \"plane_wave\" source in degrees. \n"
            "       - psi          -> Rotation angle of the electric field around the wavevector of the \"plane_wave\" source in degrees. \n"
            "                         For psi=0, the electric field is parallel to \"k x z\", where k is the wavevector of the plane wave. \n"
            "       - frequency    -> Carrier energy hbar*omega in eV.\n"
            "       - t0           -> Time origin of the source in fs.\n"
            "       - tau          -> Gaussian envelope parameter in fs: exp(-((t-t0)/tau)^2).\n"
            "       - t_init       -> Initial time of the source in fs. The source will be turned on at this time step.\n"
            "       - t_end        -> Final time of the source in fs. The source will be turned off after this time step.\n"
            "       - phase        -> Carrier phase in radians.\n"
            "       - x_min, x_max -> Minimum and maximum x coordinates of the region limited for the plane wave source in nm. \n"
            "       - y_min, y_max -> Minimum and maximum y coordinates of the region limited for the plane wave source in nm. \n"
            "       - z_min, z_max -> Minimum and maximum z coordinates in nm. If both are omitted,\n"
            "                         both default to 0 for 1D/2D; provide both for 3D.\n"

            "   Variables for gaussbeam source \n"
            "       - field_amp    -> Electric-field amplitude in V/nm.\n"
            "       - phi          -> Angle between the x-axis and the projection of the wavevector of the \"gaussbeam\" source on the xy-plane in degrees. \n"
            "       - theta        -> Angle between the z-axis and the wavevector of the \"gaussbeam\" source in degrees. \n"
            "       - psi          -> Rotation angle of the electric field around the wavevector of the \"gaussbeam\" source in degrees. \n"
            "                         For psi=0, the electric field is parallel to \"k x z\", where k is the wavevector of the gaussbeam. \n"
            "       - frequency    -> Carrier energy hbar*omega in eV.\n"
            "       - t0           -> Time origin of the source in fs.\n"
            "       - tau          -> Gaussian envelope standard deviation in fs: exp(-(t-t0)^2/(2*tau^2)).\n"
            "       - phase        -> Carrier phase in radians.\n"
            "       - w0           -> Beam waist of the gaussbeam in nm.\n"
            "       - r0(3)        -> Array of coordinates of the focus of the gaussbeam in nm.\n"
            "       - d_src        -> Distance in nm from the focus to the source. \n"
            "                         This distance is measured along the propagation direction of the gaussbeam. \n"
            "       - length       -> Size of the line (for the 2D case) or one side of the plane (for the 3D case) where the source will be inserted in nm. \n"
            "       - height       -> Height of the plane (for the 3D case) where the source will be inserted in nm. \n "

            " \n"
            "file_exists  -> Whether the sources.in file already exists. If True, the new source will be added \n"
            "                at the end of the file. Default: False.\n"
            "output_dir   -> Existing directory where the input file is created. Default: \".\".\n")

        return

    if source_type is None or source_type != "point" and source_type != "plane_wave" and source_type != "gaussbeam":
        print("Error: source_type must be specified.")
        return
    
    if source_type == "point":
        if polarization is None or field_amp is None or frequency is None or t0 is None or tau is None or t_init is None or t_end \
        is None or phase is None or r0 is None or radius is None:
        
            print("Error: polarization, field_amp, frequency, t0, tau, t_init, t_end, phase, r0 and radius must be specified for a \"point\" source.")
            return

    if source_type == "plane_wave":
        if field_amp is None or frequency is None or t0 is None or tau is None or t_init is None or t_end is None or phase is None \
        or phi is None or theta is None or psi is None or x_min is None or x_max is None or y_min is None or y_max is None:
    
            print("Error: field_amp, frequency, t0, tau, t_init, t_end, phase, phi, theta, psi, x_min, x_max, y_min and y_max \n"
                  "       must be specified for a \"plane_wave\" source.")
            return

    if source_type == "gaussbeam":
        if field_amp is None or phi is None or theta is None or psi is None or frequency is None or t0 is None or tau is None \
        or phase is None or w0 is None or r0 is None or d_src is None or length is None or height is None:
        
            print("Error: field_amp, phi, theta, psi, frequency, t0, tau, phase, w0, r0, d_src, length and height must be specified for a \"gaussbeam\" source.")
            return
        
    if source_type in ("point", "gaussbeam"):
        if not isinstance(r0, (builtins.list, tuple, np.ndarray)) or np.shape(r0) != (3,):
            print("Error: r0 must contain exactly three coordinates.")
            return

    if source_type == "point" and polarization not in ("x", "y", "z"):
        print("Error: polarization must be 'x', 'y' or 'z'.")
        return

    if z_min is None and z_max is None and source_type == "plane_wave":
        print("Warning: z_min and z_max will be equal to 0.0 for the \"plane_wave\" source. Specify both for 3D simulations.")
        z_min = 0.0
        z_max = 0.0
    elif source_type == "plane_wave" and (z_min is None or z_max is None):
        print("Error: z_min and z_max must either both be specified or both be omitted.")
        return

    

    if file_exists:
        mode = "a"
    else:
        mode = "w"

    source_file = open(Path(output_dir) / "sources.in", mode)

    if source_type == "point":
        source_file.write("\"" + source_type + "\"   \"" + polarization + "\"   " + str(field_amp) + "   " + str(frequency) + "   " +
                          str(t0) + "   " + str(tau) + "   " + str(r0[0]) + " " + str(r0[1]) + " " + str(r0[2]) + "   " +
                          str(radius) + "   " + str(t_init) + "   " + str(t_end) + "   " + str(phase) + "\n")
        
    if source_type == "plane_wave":
        source_file.write("\"" + source_type + "\"   " + str(field_amp) + "   " + str(phi)+ "   " + str(theta) + "   " + str(psi) + "   " + \
        str(frequency) + "   " + str(t0) + "   " + str(tau) + "   " + str(x_min) + " " + str(x_max) + " " + str(y_min) + " " +  \
        str(y_max) + " " + str(z_min) + " " + str(z_max) + "   " + str(t_init) + "   " + str(t_end) + "   " + str(phase) + "\n")

    if source_type == "gaussbeam":
        source_file.write("\"" + source_type + "\"   " + str(field_amp) + "   " + str(phi)+ "   " + str(theta) + "   " + str(psi) + "   " + \
        str(frequency) + "   " + str(phase) + "   " + str(r0[0]) + " " + str(r0[1]) + " " + str(r0[2]) + "   " + str(w0) + "   " +    \
        str(t0) + "   "+ str(tau) + "   " + str(d_src) + "   " + str(length) + "   " + str(height) + "\n")
    source_file.close()

    return

########################################################################################################################################################################################################################
