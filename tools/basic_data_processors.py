from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt

au_to_eV = 27.2114
au_to_fs = 2.4188843265864e-2


def list(help=False):
    """Print the available data-processing functions.

    help: print this description instead of the function list.
    Pass help=True to any listed function for its arguments and return values.
    """
    if help:
        print(
            "Print the available data-processing functions.\n\n"
            "help -> Print this description instead of the function list.\n"
            "        Pass help=True to any listed function for its arguments and return values."
        )
        return
    print(
        "list, read_file, get_fourier_transform\n"
        "read_point_detector_file, plot_point_detector\n"
        "read_line_detector_file\n"
        "read_area_or_volume_detector_file, plot_area_detector\n"
        "read_energy_and_dipole_file, plot_energy_and_dipole\n"
        "read_dftb_xyz_file, read_tb_populations_file\n"
        "plot_abs_spectrum, plot_trans_spectrum\n"
        "Legacy aliases: plot_abs_spectrum_1D, plot_trans_spectrum_1D"
    )


def _numeric_data(filename):
    data = np.loadtxt(filename, comments="#", ndmin=2)
    if data.size == 0:
        raise ValueError(f"No numeric data found in {filename}")
    return data


def _header_lines(filename):
    with open(filename, encoding="utf-8") as infile:
        headers = []
        for line in infile:
            if line.lstrip().startswith("#"):
                headers.append(line.strip())
            elif line.strip():
                break
        return tuple(headers)


def _field_info(filename):
    for line in _header_lines(filename):
        match = re.search(r"\b([EH][xyz])\s*\(([^)]+)\)", line, re.IGNORECASE)
        if match:
            return match.group(1)[0].upper() + match.group(1)[1].lower(), match.group(2)
    raise ValueError(f"No field component and units found in the header of {filename}")


def _time_from_header(line, unit):
    match = re.match(r"\s*#\s*Time\s*=\s*([^\s,]+)\s*\(([^)]+)\)", line, re.IGNORECASE)
    if not match or match.group(2).lower() != unit.lower():
        raise ValueError(f"Expected a time header in {unit}: {line.rstrip()}")
    return float(match.group(1).replace("D", "E").replace("d", "e"))


def read_file(filename=None, col_x=None, col_y=None, help=False):
    """Read two zero-based numeric columns from a text file.

    filename: path to the file; lines beginning with # are ignored.
    col_x, col_y: zero-based column indices.
    Returns two one-dimensional arrays, in the units written in the file.
    help: print this description.
    """
    if help:
        print(
            "Read two zero-based numeric columns from a text file.\n\n"
            "filename -> Path to the file; lines beginning with # are ignored.\n"
            "col_x    -> Zero-based column index for the first array.\n"
            "col_y    -> Zero-based column index for the second array.\n"
            "Returns two one-dimensional arrays in the units written in the file."
        )
        return
    if filename is None or col_x is None or col_y is None:
        raise ValueError("filename, col_x and col_y are required")
    data = _numeric_data(filename)
    return data[:, col_x], data[:, col_y]


def get_fourier_transform(data=None, time_step=None, help=False):
    """Calculate a zero-padded discrete Fourier transform.

    data: one-dimensional samples; time_step: positive spacing in the desired
    time unit. Returns angular frequencies in radians per time unit and the
    unnormalised complex FFT, both with ten times the number of input samples.
    help: print this description.
    """
    if help:
        print(
            "Calculate a zero-padded discrete Fourier transform.\n\n"
            "data      -> One-dimensional samples.\n"
            "time_step -> Positive sample spacing in the desired time unit.\n"
            "Returns angular frequencies in radians per time unit and the unnormalised\n"
            "complex FFT, both with ten times the number of input samples."
        )
        return
    if data is None or time_step is None:
        raise ValueError("data and time_step are required")
    data = np.asarray(data)
    if data.ndim != 1 or data.size == 0 or not np.isfinite(time_step) or time_step <= 0:
        raise ValueError("data must be nonempty and one-dimensional, and time_step must be positive")
    n = 10 * len(data)
    return np.fft.fftfreq(n, d=time_step) * 2 * np.pi, np.fft.fft(data, n=n)


def read_point_detector_file(filename=None, help=False):
    """Read a point.dat detector file.

    filename: path to point.dat.
    Returns time (fs) and field arrays. Fields are in V/nm for E or e/(fs*nm)
    for H, as written in the file header.
    help: print this description.
    """
    if help:
        print(
            "Read a point detector file.\n\n"
            "filename -> Path to point.dat.\n"
            "Returns time (fs) and field arrays. Fields are in V/nm for E or\n"
            "e/(fs*nm) for H, as written in the file header."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    data = _numeric_data(filename)
    if data.shape[1] != 2:
        raise ValueError(f"Expected time and one field column in {filename}")
    return data[:, 0], data[:, 1]


def plot_point_detector(filename=None, x_lim=None, y_lim=None, help=False):
    """Plot a point detector field against time.

    filename: path to point.dat. x_lim: optional time limits in fs.
    y_lim: optional field limits in the units printed in the file header.
    help: print this description.
    """
    if help:
        print(
            "Plot a point detector field against time.\n\n"
            "filename -> Path to point.dat.\n"
            "x_lim    -> Optional time limits in fs. Default: None.\n"
            "y_lim    -> Optional field limits in the units in the file header. Default: None."
        )
        return
    time, field = read_point_detector_file(filename)
    name, unit = _field_info(filename)
    _, ax = plt.subplots()
    ax.plot(time, field)
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel(f"{name} ({unit})")
    if x_lim is not None:
        ax.set_xlim(*x_lim)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    plt.tight_layout()
    plt.show()


def read_line_detector_file(filename=None, help=False):
    """Read a line detector file, such as Ex_line_x.dat.

    filename: path to the line file.
    Returns time (fs), coordinates (nm), and a field array of shape
    (number of times, number of coordinates). Fields are in V/nm for E or
    e/(fs*nm) for H. Coordinate order follows the file.
    help: print this description.
    """
    if help:
        print(
            "Read a line detector file, such as Ex_line_x.dat.\n\n"
            "filename -> Path to the line file.\n"
            "Returns time (fs), coordinates (nm), and a field array with shape\n"
            "(number of times, number of coordinates). Fields are in V/nm for E or\n"
            "e/(fs*nm) for H. Coordinate order follows the file."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    with open(filename, encoding="utf-8") as infile:
        direction = infile.readline()
        coordinate_line = infile.readline()
        time_header = infile.readline()
    if not direction.lstrip().startswith("# Direction") or not coordinate_line.lstrip().startswith("#"):
        raise ValueError(f"Invalid line detector header in {filename}")
    if not time_header.lstrip().startswith("# Time"):
        raise ValueError(f"Missing line detector time header in {filename}")
    coordinates = np.array([float(value) for value in coordinate_line.lstrip()[1:].split()])
    data = _numeric_data(filename)
    if coordinates.size == 0 or data.shape[1] != coordinates.size + 1:
        raise ValueError(f"Line detector coordinate and field counts differ in {filename}")
    return data[:, 0], coordinates, data[:, 1:]


def read_area_or_volume_detector_file(filename=None, help=False):
    """Read one plane or volume detector snapshot.

    filename: path to the snapshot, including its nine-digit print-step number.
    Returns time (fs), coordinates (nm), and fields: coordinates have shape
    (number of points, 2) for a plane or (number of points, 3) for a volume;
    fields have shape (number of points,). E is in V/nm and H in e/(fs*nm).
    Plane coordinate columns follow the axis order in the file header.

    help: print this description.
    """
    if help:
        print(
            "Read one plane or volume detector snapshot.\n\n"
            "filename -> Path to the snapshot, including its nine-digit print-step number.\n"
            "Returns time (fs), coordinates (nm), and fields. Coordinates have shape\n"
            "(number of points, 2) for a plane or (number of points, 3) for a volume;\n"
            "fields have shape (number of points,). Fields are in V/nm for E or\n"
            "e/(fs*nm) for H. Plane coordinates follow the axis order in the file header."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    with open(filename, encoding="utf-8") as infile:
        time = _time_from_header(infile.readline(), "fs")
    data = _numeric_data(filename)
    if data.shape[1] not in (3, 4):
        raise ValueError(f"Expected two or three coordinates and a field in {filename}")
    return time, data[:, :-1], data[:, -1]


def plot_area_detector(filename=None, x_lim=None, y_lim=None, color_lim=None, help=False):
    """Plot a plane detector snapshot as a density plot.

    filename: path to a plane snapshot including its print-step number.
    x_lim, y_lim: optional limits in nm along the first and second axes in
    the file. color_lim: optional field limits in V/nm or e/(fs*nm).
    help: print this description.
    """
    if help:
        print(
            "Plot a plane detector snapshot as a density plot.\n\n"
            "filename  -> Path to the plane snapshot, including its print-step number.\n"
            "x_lim     -> Optional limits in nm along the first axis. Default: None.\n"
            "y_lim     -> Optional limits in nm along the second axis. Default: None.\n"
            "color_lim -> Optional field limits in V/nm or e/(fs*nm). Default: None."
        )
        return
    time, coordinates, fields = read_area_or_volume_detector_file(filename)
    if coordinates.shape[1] != 2:
        raise ValueError("A plane snapshot is required for a density plot")
    headers = _header_lines(filename)
    axes = re.findall(r"\b([xyz])\s*\(nm\)", headers[1], re.IGNORECASE)
    if len(axes) != 2:
        raise ValueError(f"Cannot determine plane axes from the header of {filename}")
    name, unit = _field_info(filename)
    x, x_indices = np.unique(coordinates[:, 0], return_inverse=True)
    y, y_indices = np.unique(coordinates[:, 1], return_inverse=True)
    if np.unique(np.column_stack((x_indices, y_indices)), axis=0).shape[0] != len(fields):
        raise ValueError(f"Duplicate plane coordinates in {filename}")
    grid = np.full((len(y), len(x)), np.nan)
    grid[y_indices, x_indices] = fields
    fig, ax = plt.subplots()
    image = ax.pcolormesh(x, y, np.ma.masked_invalid(grid), shading="auto")
    if color_lim is not None:
        image.set_clim(*color_lim)
    fig.colorbar(image, ax=ax, label=f"{name} ({unit})")
    ax.set_xlabel(f"{axes[0]} (nm)")
    ax.set_ylabel(f"{axes[1]} (nm)")
    ax.set_title(f"Time = {time:g} fs")
    if x_lim is not None:
        ax.set_xlim(*x_lim)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    plt.tight_layout()
    plt.show()


def read_energy_and_dipole_file(filename=None, help=False):
    """Read energy_and_dipole.dat for all printed molecular systems.

    filename: path to the file. Returns a dictionary keyed by molecule ID;
    each value contains arrays 'time' (fs), 'energy' (eV), and 'mu_x',
    'mu_y', 'mu_z' (e*nm). Molecules need not occur at every time step.
    help: print this description.
    """
    if help:
        print(
            "Read energy_and_dipole.dat for all printed molecular systems.\n\n"
            "filename -> Path to energy_and_dipole.dat.\n"
            "Returns a dictionary keyed by molecule ID, with arrays 'time' (fs),\n"
            "'energy' (eV), and 'mu_x', 'mu_y', 'mu_z' (e*nm) for each molecule.\n"
            "Molecules need not occur at every time step."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    molecule_data = {}
    current_time = None
    with open(filename, encoding="utf-8") as infile:
        for line in infile:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("# Time"):
                current_time = _time_from_header(stripped, "fs")
            elif stripped.startswith("#"):
                continue
            else:
                parts = stripped.split()
                if current_time is None or len(parts) != 5:
                    raise ValueError(f"Invalid energy and dipole record in {filename}: {stripped}")
                mol_id = int(parts[0])
                values = [float(value) for value in parts[1:]]
                if mol_id not in molecule_data:
                    molecule_data[mol_id] = {key: [] for key in ("time", "energy", "mu_x", "mu_y", "mu_z")}
                for key, value in zip(("time", "energy", "mu_x", "mu_y", "mu_z"), (current_time, *values)):
                    molecule_data[mol_id][key].append(value)
    if not molecule_data:
        raise ValueError(f"No energy and dipole records found in {filename}")
    for values in molecule_data.values():
        for key in values:
            values[key] = np.asarray(values[key])
    return molecule_data


def plot_energy_and_dipole(filename=None, molecule_ids=None, quantity="energy",
                           x_lim=None, y_lim=None, help=False):
    """Plot energy or one dipole component for selected molecular systems.

    filename: path to energy_and_dipole.dat. molecule_ids: nonempty sequence
    of molecule IDs. quantity: 'energy', 'mu_x', 'mu_y' or 'mu_z'.
    x_lim: optional time limits in fs; y_lim: optional limits in eV for
    energy or e*nm for dipole components.
    help: print this description.
    """
    if help:
        print(
            "Plot energy or one dipole component for selected molecular systems.\n\n"
            "filename     -> Path to energy_and_dipole.dat.\n"
            "molecule_ids -> Nonempty sequence of molecule IDs.\n"
            "quantity     -> 'energy', 'mu_x', 'mu_y' or 'mu_z'. Default: 'energy'.\n"
            "x_lim        -> Optional time limits in fs. Default: None.\n"
            "y_lim        -> Optional limits in eV for energy or e*nm for dipole. Default: None."
        )
        return
    if filename is None or molecule_ids is None or len(molecule_ids) == 0:
        raise ValueError("filename and a nonempty molecule_ids sequence are required")
    if quantity not in ("energy", "mu_x", "mu_y", "mu_z"):
        raise ValueError("quantity must be energy, mu_x, mu_y or mu_z")
    data = read_energy_and_dipole_file(filename)
    missing = [mol_id for mol_id in molecule_ids if mol_id not in data]
    if missing:
        raise ValueError(f"Molecule IDs not found in {filename}: {missing}")
    _, ax = plt.subplots()
    for mol_id in molecule_ids:
        ax.plot(data[mol_id]["time"], data[mol_id][quantity], label=f"mol {mol_id}")
    ax.set_xlabel("Time (fs)")
    ax.set_ylabel("Energy (eV)" if quantity == "energy" else f"Dipole {quantity[-1]} (e*nm)")
    ax.legend()
    if x_lim is not None:
        ax.set_xlim(*x_lim)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    plt.tight_layout()
    plt.show()


def read_dftb_xyz_file(filename=None, help=False, return_velocities=False):
    """Read all frames of one DFTB molecule XYZ output file.

    filename: path to molecule_NNNNNNN.xyz. Returns time (fs) and coordinates
    (Angstrom) with shape (number of frames, number of atoms, 3).
    return_velocities: if True, also return velocities (Angstrom/ps) with the
    same shape, or None if absent. Charge columns are ignored. All frames
    must contain the same atoms and, when requested, consistent velocity data.
    help: print this description.
    """
    if help:
        print(
            "Read all frames of one DFTB molecule XYZ output file.\n\n"
            "filename          -> Path to molecule_NNNNNNN.xyz.\n"
            "return_velocities -> Also return velocities if True. Default: False.\n"
            "Returns time (fs) and coordinates (Angstrom) with shape\n"
            "(number of frames, number of atoms, 3). If requested, velocities have\n"
            "the same shape in Angstrom/ps, or are None if absent. Charge columns are\n"
            "ignored. All frames must contain the same atoms and, when requested,\n"
            "consistent velocity data."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    times, frames, velocities = [], [], []
    atom_names = None
    has_velocities = None
    with open(filename, encoding="utf-8") as infile:
        while True:
            count_line = infile.readline()
            if not count_line:
                break
            if not count_line.strip():
                continue
            n_atoms = int(count_line.strip())
            if n_atoms <= 0:
                raise ValueError(f"Invalid atom count in {filename}")
            time = _time_from_header(infile.readline(), "fs")
            names, frame, frame_velocities = [], [], []
            for _ in range(n_atoms):
                parts = infile.readline().split()
                if len(parts) < 4:
                    raise ValueError(f"Incomplete XYZ frame in {filename}")
                names.append(parts[0])
                frame.append([float(value) for value in parts[1:4]])
                if return_velocities:
                    if len(parts) not in (4, 5, 7, 8):
                        raise ValueError(f"Invalid XYZ atom record in {filename}")
                    present = len(parts) in (7, 8)
                    if has_velocities is not None and present != has_velocities:
                        raise ValueError(f"Inconsistent XYZ velocity data in {filename}")
                    has_velocities = present
                    if present:
                        frame_velocities.append([float(value) for value in parts[4:7]])
            if atom_names is not None and names != atom_names:
                raise ValueError(f"Atom names or ordering change between frames in {filename}")
            atom_names = names
            times.append(time)
            frames.append(frame)
            if return_velocities and has_velocities:
                velocities.append(frame_velocities)
    if not frames:
        raise ValueError(f"No XYZ frames found in {filename}")
    if return_velocities:
        return np.asarray(times), np.asarray(frames), np.asarray(velocities) if has_velocities else None
    return np.asarray(times), np.asarray(frames)


def read_tb_populations_file(filename=None, help=False):
    """Read one TB molecule's occupations_mol_NNNNNNN.dat file.

    filename: path to the file. Returns time (fs) and dimensionless
    populations with shape (number of times, number of basis states), in
    the order written by MARADO.
    help: print this description.
    """
    if help:
        print(
            "Read one TB molecule's occupations_mol_NNNNNNN.dat file.\n\n"
            "filename -> Path to the occupations file.\n"
            "Returns time (fs) and dimensionless populations with shape\n"
            "(number of times, number of basis states), in the order written by MARADO."
        )
        return
    if filename is None:
        raise ValueError("filename is required")
    data = _numeric_data(filename)
    if data.shape[1] < 2:
        raise ValueError(f"Expected time and at least one population column in {filename}")
    return data[:, 0], data[:, 1:]


def _detector_path(directory, detector):
    return Path(directory) / f"output_detector_{detector:07d}" / "point.dat"


def _point_pair(directory, electric_detector, magnetic_detector):
    electric_path = _detector_path(directory, electric_detector)
    magnetic_path = _detector_path(directory, magnetic_detector)
    e_name, _ = _field_info(electric_path)
    h_name, _ = _field_info(magnetic_path)
    if e_name[0] != "E" or h_name[0] != "H":
        raise ValueError("The electric and magnetic detectors must contain E and H fields respectively")
    time, electric = read_point_detector_file(electric_path)
    h_time, magnetic = read_point_detector_file(magnetic_path)
    if time.shape != h_time.shape or not np.allclose(time, h_time, rtol=1e-10, atol=1e-12):
        raise ValueError("Electric and magnetic detector times do not match")
    if len(time) < 2:
        raise ValueError("At least two detector time samples are required")
    steps = np.diff(time)
    dt = steps[0]
    if dt <= 0 or not np.allclose(steps, dt, rtol=1e-5, atol=abs(dt) * 1e-8):
        raise ValueError("Detector times must be increasing and uniformly spaced")
    return time, electric, magnetic, e_name, h_name


def _poynting_sign(e_name, h_name, direction):
    if not isinstance(direction, str):
        raise ValueError("direction must be x, y, z, +x, +y, +z, -x, -y or -z")
    direction = direction.lower()
    if direction not in ("x", "y", "z", "+x", "+y", "+z", "-x", "-y", "-z"):
        raise ValueError("direction must be x, y, z, +x, +y, +z, -x, -y or -z")
    axes = "xyz"
    e_axis, h_axis, component = axes.index(e_name[1]), axes.index(h_name[1]), axes.index(direction[-1])
    basis = np.eye(3)
    sign = np.cross(basis[e_axis], basis[h_axis])[component]
    if sign == 0:
        raise ValueError(f"{e_name} and {h_name} do not contribute to the {direction} Poynting component")
    return -sign if direction.startswith("-") else sign


def _spectrum_terms(directory, e_detector, h_detector, direction, e_detector_2, h_detector_2):
    if (e_detector_2 is None) != (h_detector_2 is None):
        raise ValueError("Both E_detector_2 and H_detector_2 must be provided together")
    pairs = [(e_detector, h_detector)]
    if e_detector_2 is not None:
        pairs.append((e_detector_2, h_detector_2))
    terms = []
    time = None
    for e_index, h_index in pairs:
        pair_time, electric, magnetic, e_name, h_name = _point_pair(directory, e_index, h_index)
        if time is not None and (time.shape != pair_time.shape or
                                 not np.allclose(time, pair_time, rtol=1e-10, atol=1e-12)):
            raise ValueError("Detector pair times do not match")
        time = pair_time
        sign = _poynting_sign(e_name, h_name, direction)
        if terms and (e_name == terms[0][3] or h_name == terms[0][4]):
            raise ValueError("The second detector pair must provide the other cross-product term")
        terms.append((electric, magnetic, sign, e_name, h_name))
    return time, terms


def _plot_spectrum(time, terms, x_lim, y_lim):
    spectrum = None
    for electric, magnetic, sign in terms:
        frequency, e_fft = get_fourier_transform(electric, time[1] - time[0])
        _, h_fft = get_fourier_transform(magnetic, time[1] - time[0])
        contribution = sign * np.conj(e_fft) * h_fft
        spectrum = contribution if spectrum is None else spectrum + contribution
    energy = frequency * au_to_fs * au_to_eV
    n = len(energy) // 2
    _, ax = plt.subplots()
    ax.plot(energy[:n], np.real(spectrum[:n]))
    ax.set_xlabel("Energy (eV)")
    ax.set_ylabel("Spectral flux (arbitrary units)")
    if x_lim is not None:
        ax.set_xlim(*x_lim)
    if y_lim is not None:
        ax.set_ylim(*y_lim)
    plt.tight_layout()
    plt.show()


def plot_abs_spectrum(only_pulse_dir=None, sample_dir=None, E_detector=1, H_detector=2,
                      x_lim=(0, 20), y_lim=None, help=False, direction="-z", *,
                      Ex_detector=None, Hy_detector=None, E_detector_2=None, H_detector_2=None):
    """Plot the difference-field spectral flux, historically called absorption.

    only_pulse_dir, sample_dir: reference and sample simulation directories.
    E_detector, H_detector: point-detector indices for one E and one H
    component (defaults 1 and 2). Their components are read from headers.
    direction: signed Cartesian direction of the E cross H contribution,
    e.g. '+x' or '-z' (default '-z', preserving the old Ex/Hy sign).
    E_detector_2, H_detector_2: optional second detector pair for the other
    cross-product term; both must be given together.
    x_lim: energy limits in eV; y_lim: optional spectral-flux limits.
    Ex_detector, Hy_detector: legacy aliases for E_detector, H_detector.
    help: print this description.

    This plots Re[conj(FFT(E_sample-E_reference))*FFT(H_sample-H_reference)]
    with the selected cross-product sign. It is not a general absorbed-power
    spectrum. One pair gives one cross-product term; supply both pairs for
    the full Cartesian component. FFT amplitudes are unnormalised and the
    vertical axis is in arbitrary units.
    """
    if help:
        print(
            "Plot the difference-field spectral flux, historically called absorption.\n\n"
            "only_pulse_dir -> Reference simulation directory.\n"
            "sample_dir     -> Sample simulation directory.\n"
            "E_detector     -> Electric point-detector index. Default: 1.\n"
            "H_detector     -> Magnetic point-detector index. Default: 2.\n"
            "x_lim          -> Energy limits in eV. Default: (0, 20).\n"
            "y_lim          -> Optional spectral-flux limits. Default: None.\n"
            "direction      -> Signed Cartesian direction of E cross H, e.g. '+x' or '-z'.\n"
            "                  Default: '-z', preserving the old Ex/Hy sign.\n"
            "Ex_detector    -> Legacy alias for E_detector. Default: None.\n"
            "Hy_detector    -> Legacy alias for H_detector. Default: None.\n"
            "E_detector_2   -> Optional electric detector for the other cross-product term.\n"
            "H_detector_2   -> Optional magnetic detector for that term; both must be given.\n"
            "                  Detector components are read from file headers.\n\n"
            "Plots Re[conj(FFT(E_sample-E_reference))*FFT(H_sample-H_reference)]\n"
            "with the selected cross-product sign. This is not a general absorbed-power\n"
            "spectrum. One pair gives one term; use both pairs for the full Cartesian\n"
            "component. FFT amplitudes are unnormalised and the vertical axis is in\n"
            "arbitrary units."
        )
        return
    if only_pulse_dir is None or sample_dir is None:
        raise ValueError("only_pulse_dir and sample_dir are required")
    if Ex_detector is not None:
        E_detector = Ex_detector
    if Hy_detector is not None:
        H_detector = Hy_detector
    time, ref_terms = _spectrum_terms(only_pulse_dir, E_detector, H_detector, direction,
                                      E_detector_2, H_detector_2)
    sample_time, sample_terms = _spectrum_terms(sample_dir, E_detector, H_detector, direction,
                                                E_detector_2, H_detector_2)
    if time.shape != sample_time.shape or not np.allclose(time, sample_time, rtol=1e-10, atol=1e-12):
        raise ValueError("Reference and sample detector times do not match")
    terms = []
    for reference, sample in zip(ref_terms, sample_terms):
        e_ref, h_ref, sign, e_name, h_name = reference
        e_sample, h_sample, _, sample_e, sample_h = sample
        if (e_name, h_name) != (sample_e, sample_h):
            raise ValueError("Reference and sample detector field components do not match")
        terms.append((e_sample - e_ref, h_sample - h_ref, sign))
    _plot_spectrum(time, terms, x_lim, y_lim)


def plot_trans_spectrum(directory=None, E_detector=1, H_detector=2,
                        x_lim=(0, 20), y_lim=None, help=False, direction="-z", *,
                        Ex_detector=None, Hy_detector=None, E_detector_2=None, H_detector_2=None):
    """Plot the spectral flux contribution from a pair of point detectors.

    directory: simulation directory. E_detector, H_detector: indices of
    the electric and magnetic point detectors (defaults 1 and 2); components
    are read from headers. direction: signed Cartesian component of E cross H,
    e.g. '+x' or '-z' (default '-z', preserving the old Ex/Hy sign).
    E_detector_2, H_detector_2: optional second detector pair for the other
    cross-product term; both must be given together.
    x_lim: energy limits in eV; y_lim: optional spectral-flux limits.
    Ex_detector, Hy_detector: legacy aliases for E_detector, H_detector.
    help: print this description.

    Plots Re[conj(FFT(E))*FFT(H)] with the selected cross-product sign.
    One pair gives one cross-product term; supply both pairs for the full
    Cartesian component. This is not a normalised transmission coefficient.
    FFT amplitudes are unnormalised and the vertical axis is in arbitrary units.
    """
    if help:
        print(
            "Plot the spectral flux contribution from point detectors.\n\n"
            "directory    -> Simulation directory.\n"
            "E_detector   -> Electric point-detector index. Default: 1.\n"
            "H_detector   -> Magnetic point-detector index. Default: 2.\n"
            "x_lim        -> Energy limits in eV. Default: (0, 20).\n"
            "y_lim        -> Optional spectral-flux limits. Default: None.\n"
            "direction    -> Signed Cartesian direction of E cross H, e.g. '+x' or '-z'.\n"
            "                Default: '-z', preserving the old Ex/Hy sign.\n"
            "Ex_detector  -> Legacy alias for E_detector. Default: None.\n"
            "Hy_detector  -> Legacy alias for H_detector. Default: None.\n"
            "E_detector_2 -> Optional electric detector for the other cross-product term.\n"
            "H_detector_2 -> Optional magnetic detector for that term; both must be given.\n"
            "                Detector components are read from file headers.\n\n"
            "Plots Re[conj(FFT(E))*FFT(H)] with the selected cross-product sign.\n"
            "One pair gives one term; use both pairs for the full Cartesian component.\n"
            "This is not a normalised transmission coefficient. FFT amplitudes are\n"
            "unnormalised and the vertical axis is in arbitrary units."
        )
        return
    if directory is None:
        raise ValueError("directory is required")
    if Ex_detector is not None:
        E_detector = Ex_detector
    if Hy_detector is not None:
        H_detector = Hy_detector
    time, pairs = _spectrum_terms(directory, E_detector, H_detector, direction,
                                  E_detector_2, H_detector_2)
    terms = [(electric, magnetic, sign) for electric, magnetic, sign, _, _ in pairs]
    _plot_spectrum(time, terms, x_lim, y_lim)


plot_abs_spectrum_1D = plot_abs_spectrum
plot_trans_spectrum_1D = plot_trans_spectrum
