import contextlib
import io
import os
from pathlib import Path
import shlex
import tempfile
import unittest

import numpy as np

from tools import input_creators as creators


class InputCreatorsTest(unittest.TestCase):
    def setUp(self):
        self.previous_dir = os.getcwd()
        self.temp_dir = tempfile.TemporaryDirectory()
        os.chdir(self.temp_dir.name)
        Path("output files").mkdir()

    def tearDown(self):
        os.chdir(self.previous_dir)
        self.temp_dir.cleanup()

    def assert_rejected_without_overwriting(self, filename, create):
        path = Path(filename)
        path.write_text("existing input\n")
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            create()
        self.assertIn("Error:", output.getvalue())
        self.assertEqual(path.read_text(), "existing input\n")

    def test_inp_rejects_bad_vector_lengths(self):
        creators.inp_file(mxll_box_size=[3, 4])
        self.assertIn("mxll_box_size = 3.0, 4.0", Path("inp").read_text())
        for value in (1, [1, 2, 3, 4]):
            self.assert_rejected_without_overwriting(
                "inp", lambda: creators.inp_file(mxll_box_size=value)
            )

    def test_inp_writes_euler_frequency_when_requested(self):
        creators.inp_file(mxll_freq_euler=500, mxll_dt=0.01, mxll_dt_q=0.02, mxll_eps_r=2)
        text = Path("inp").read_text()
        self.assertIn("mxll_freq_euler = 500\n", text)
        self.assertIn("mxll_dt = 0.01\n", text)
        self.assertIn("mxll_dt_q = 0.02\n", text)
        self.assertIn("mxll_eps_r = 2.0\n", text)
        creators.inp_file(mxll_freq_euler=500, mxll_dt=0.01, mxll_dt_q=0.02,
                          mxll_eps_r=2, output_dir=Path("output files"))
        self.assertEqual(Path("output files/inp").read_text(), text)
        with self.assertRaises(FileNotFoundError):
            creators.inp_file(output_dir="missing directory")

    def test_inp_writes_mpi_process_grid(self):
        for values, expected in (([2], "2"), ([2, 3], "2, 3"), ([2, 3, 4], "2, 3, 4")):
            creators.inp_file(mpi_procs_per_axis=values)
            self.assertIn("mpi_procs_per_axis = " + expected + "\n", Path("inp").read_text())
        self.assert_rejected_without_overwriting(
            "inp", lambda: creators.inp_file(mpi_procs_per_axis=[1, 2, 3, 4])
        )

    def test_detector_names_match_reader(self):
        creators.detectors_file(detector_type="PLANE_ZX", detected_field="hX")
        self.assertEqual(shlex.split(Path("detectors.in").read_text())[:2], ["plane_zx", "hx"])
        original = Path("detectors.in").read_text()
        creators.detectors_file(detector_type="point", detected_field="Ex", output_dir="output files")
        creators.detectors_file(detector_type="point", detected_field="Ey",
                                file_exist=True, output_dir="output files")
        self.assertEqual(len(Path("output files/detectors.in").read_text().splitlines()), 2)
        self.assertEqual(Path("detectors.in").read_text(), original)
        self.assert_rejected_without_overwriting(
            "detectors.in",
            lambda: creators.detectors_file(detector_type="plane_xz", detected_field="Ex"),
        )

    def test_medium_1d_points_and_invalid_material(self):
        creators.medium_file(coordinates=[[1], [2], [3], [4]])
        self.assertEqual(
            Path("medium_0001.in").read_text().splitlines(),
            ['"dielectric"', "1.0", "1", "2", "3", "4"],
        )
        creators.medium_file(coordinates=[1, 2])
        self.assertEqual(Path("medium_0001.in").read_text().splitlines()[-1], "1 2")
        creators.medium_file(coordinates=[[1, 2, 3], [4, 5, 6]])
        self.assertEqual(Path("medium_0001.in").read_text().splitlines()[-2:], ["1 2 3", "4 5 6"])
        creators.medium_file(file_number=7, coordinates=[[1, 2, 3], [4, 5, 6]], output_dir="output files")
        self.assertEqual(Path("output files/medium_0007.in").read_text(), Path("medium_0001.in").read_text())
        self.assert_rejected_without_overwriting(
            "medium_0001.in",
            lambda: creators.medium_file(medium_type="drude", coordinates=[[0]]),
        )
        self.assert_rejected_without_overwriting(
            "medium_0001.in",
            lambda: creators.medium_file(medium_type="drude-lorentz", material="Cu", coordinates=[[0]]),
        )

    def test_group_1d_coordinates_and_selection(self):
        for coordinates in ([0, 1], [[0], [1]], np.array([0, 1])):
            creators.mol_group_file(
                number_of_q_systems=2, mol_file_list=[1, 2], coordinates=coordinates,
                print_options="print_selected", print_list=[1],
            )
            lines = [shlex.split(line) for line in Path("mol_group_0000001.in").read_text().splitlines()]
            self.assertEqual(lines[1:], [["1", "1", "0", "print_off"], ["2", "2", "1", "print_on"]])
        creators.mol_group_file(number_of_q_systems=2, mol_file_list=[1, 2],
                                coordinates=[[1, 2, 3], [4, 5, 6]])
        lines = [line.split() for line in Path("mol_group_0000001.in").read_text().splitlines()]
        self.assertEqual(lines[1:], [["1", "1", "1", "2", "3"], ["2", "2", "4", "5", "6"]])
        creators.mol_group_file(file_number=7, number_of_q_systems=2, mol_file_list=[1, 2],
                                coordinates=[[1, 2, 3], [4, 5, 6]], output_dir="output files")
        self.assertEqual(Path("output files/mol_group_0000007.in").read_text(),
                         Path("mol_group_0000001.in").read_text())
        self.assert_rejected_without_overwriting(
            "mol_group_0000001.in",
            lambda: creators.mol_group_file(number_of_q_systems=1, mol_file_list=[1],
                                            coordinates=[0], q_system_type="bad"),
        )
        self.assert_rejected_without_overwriting(
            "mol_group_0000001.in",
            lambda: creators.mol_group_file(number_of_q_systems=1, mol_file_list=[1],
                                            coordinates=[0], print_options="print_selected", print_list=[1]),
        )

    def test_tb_matrices_are_checked_before_writing(self):
        zero = [[0, 0], [0, 0]]
        args = dict(n_basis=2, n_particles=1, basis_type="atomic",
                    H0=[[2.3, 0], [0, 0]], mu_x=[[0.25, 0], [0, 0]],
                    mu_y=zero, mu_z=zero, rho_init=[[1, 0], [0, 0]])
        creators.tb_molecule_file(**args)
        lines = Path("molecule_0000001.in").read_text().splitlines()
        self.assertEqual(lines[:3], ["2   1", "atomic_basis   print_occ_off   set_initial_occ_on",
                                     "external_src_off"])
        self.assertEqual([float(value) for value in lines[3].split()[2:4]], [2.3, 0.25])
        self.assertEqual([len(line.split()) for line in lines[3:]], [8, 8, 8, 8])
        creators.tb_molecule_file(**args, file_number=7, output_dir="output files")
        self.assertEqual(Path("output files/molecule_0000007.in").read_text(),
                         Path("molecule_0000001.in").read_text())
        self.assert_rejected_without_overwriting(
            "molecule_0000001.in", lambda: creators.tb_molecule_file(**{**args, "basis_type": "bad"})
        )
        self.assert_rejected_without_overwriting(
            "molecule_0000001.in", lambda: creators.tb_molecule_file(**{**args, "H0": [[0]]})
        )

    def test_dftb_shapes_are_checked_before_writing(self):
        args = dict(n_atoms=2, dynamics_type="ehrenfest", atoms_list=["H", "H"],
                    atom_coordinates=[[0, 0, 0], [1, 0, 0]],
                    dftb_params={"Hamiltonian": {"DFTB": {"SCC": True, "Example": [1, 2]}}})
        creators.dftb_molecule_file(**args)
        lines = Path("molecule_0000001.in").read_text().splitlines()
        self.assertEqual(shlex.split(lines[0]),
                         ["ehrenfest", "print_coordinates_off", "print_charges_off", "print_velocities_off"])
        self.assertEqual(lines[1:3], ["2", ""])
        self.assertEqual(len(shlex.split(lines[3])), 7)
        self.assertIn("Hamiltonian {", lines)
        self.assertIn("        Example = 1 2", lines)
        creators.dftb_molecule_file(**args, file_number=8, output_dir=Path("output files"))
        self.assertEqual(Path("output files/molecule_0000008.in").read_text(),
                         Path("molecule_0000001.in").read_text())
        self.assert_rejected_without_overwriting(
            "molecule_0000001.in",
            lambda: creators.dftb_molecule_file(**{**args, "atom_coordinates": [[0, 0, 0]]}),
        )
        self.assert_rejected_without_overwriting(
            "molecule_0000001.in", lambda: creators.dftb_molecule_file(**args, euler_steps=500)
        )

    def test_dftb_electronic_atom_records_and_external_source(self):
        creators.dftb_molecule_file(n_atoms=1, dynamics_type="electrons",
                                    atoms_list=["H"], atom_coordinates=[[1, 2, 3]],
                                    external_src_file="field.dat")
        lines = Path("molecule_0000001.in").read_text().splitlines()
        self.assertEqual(lines[1:3], ["1", ""])
        self.assertEqual(shlex.split(lines[3]), ["H", "1", "2", "3"])
        self.assertEqual(lines[4], "field.dat")

    def test_sources_validate_coordinates_and_paired_bounds(self):
        point = dict(source_type="point", polarization="x", field_amp=0.125, frequency=2,
                     t0=3, tau=4, t_init=0, t_end=5, phase=0, r0=np.array([1, 2, 3]), radius=1)
        creators.sources_file(**point)
        self.assertEqual(len(shlex.split(Path("sources.in").read_text())), 13)
        self.assertEqual(float(shlex.split(Path("sources.in").read_text())[2]), 0.125)
        original = Path("sources.in").read_text()
        creators.sources_file(**point, output_dir="output files")
        creators.sources_file(**point, file_exists=True, output_dir="output files")
        self.assertEqual(Path("output files/sources.in").read_text(), original * 2)
        self.assertEqual(Path("sources.in").read_text(), original)
        self.assert_rejected_without_overwriting(
            "sources.in", lambda: creators.sources_file(**{**point, "r0": [1, 2]})
        )
        plane = dict(source_type="plane_wave", field_amp=1, frequency=2, t0=3, tau=4,
                     t_init=0, t_end=5, phase=0, phi=0, theta=0, psi=0,
                     x_min=-1, x_max=1, y_min=-1, y_max=1)
        creators.sources_file(**plane)
        self.assertEqual(len(shlex.split(Path("sources.in").read_text())), 17)
        self.assert_rejected_without_overwriting(
            "sources.in", lambda: creators.sources_file(**{**plane, "z_min": 0})
        )
        beam = dict(source_type="gaussbeam", field_amp=1, frequency=2, t0=3, tau=4,
                    phase=0, phi=0, theta=0, psi=0, r0=(1, 2, 3), w0=1,
                    d_src=1, length=1, height=1)
        creators.sources_file(**beam)
        self.assertEqual(len(shlex.split(Path("sources.in").read_text())), 16)

    def test_help_describes_actual_units(self):
        functions = io.StringIO()
        with contextlib.redirect_stdout(functions):
            creators.list()
        for name in ("list", "inp_file", "detectors_file", "medium_file", "mol_group_file",
                     "tb_molecule_file", "dftb_molecule_file", "sources_file",
                     "_hsd_value_to_str", "_dftb_params_to_hsd"):
            self.assertIn(name, functions.getvalue())

        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            creators.list(help=True)
            creators.inp_file(help=True)
            creators.detectors_file(help=True)
            creators.medium_file(help=True)
            creators.mol_group_file(help=True)
            creators.tb_molecule_file(help=True)
            creators.dftb_molecule_file(help=True)
            creators.sources_file(help=True)
        self.assertEqual(output.getvalue().count("Existing directory where the input file is created"), 7)
        self.assertIn("Print the available input-creation functions", output.getvalue())
        self.assertIn("mxll_dt               -> Maxwell time step in fs", output.getvalue())
        self.assertIn("mxll_dt_q             -> Quantum time step in fs", output.getvalue())
        self.assertIn("rounded up to a whole", output.getvalue())
        self.assertIn("magnetic fields in e/(fs*nm)", output.getvalue())
        self.assertIn("Plasma energy hbar*omega in eV", output.getvalue())
        self.assertIn("Initial Hamiltonian matrix in eV", output.getvalue())
        self.assertIn("Dipole moment matrix components in e*nm", output.getvalue())
        self.assertIn("Ex Ey Ez in V/nm per quantum step", output.getvalue())
        self.assertIn("Effective electric-field amplitude in V/nm", output.getvalue())
        self.assertEqual(output.getvalue().count("Electric-field amplitude in V/nm."), 2)
        self.assertIn("Carrier phase in radians", output.getvalue())
        self.assertIn("exp(-((t-t0)/tau)^2)", output.getvalue())
        self.assertIn("exp(-(t-t0)^2/(2*tau^2))", output.getvalue())


if __name__ == "__main__":
    unittest.main()
